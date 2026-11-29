"""SuperPlots (Lord et al. 2020, J Cell Biol 219:e202001064): every cell in the background, one marker per biological
replicate, and means taken over replicates, never over cells.

`replicate` is the biological unit (animal, pool, donor, culture, independent run). `batch` is the processing unit
(plate, run, library) and only affects colour; it may be nested in, crossed with, or the same as the replicate, or absent.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence

import matplotlib.axes
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from scipy.stats import gaussian_kde

MARKERS = ('o', '^', 's', 'D', 'v', 'P', 'X', '<', '>', 'h')
SINGLE_COLOUR = '#8a8891'


@dataclass
class SuperSummary:
    """Numbers behind one SuperPlot panel."""
    points: pd.DataFrame        # one row per marker: group, replicate, batch, value, n_cells
    replicates: pd.DataFrame    # one row per group x replicate: value (mean over its batches); empty without replicates
    groups: pd.DataFrame        # indexed by group: n (replicates), mean, sd (NaN below 3 replicates)
    dropped: pd.DataFrame       # marker groups left out for having too few cells


def design_table(obs: pd.DataFrame, group: str, replicate: Optional[str], batch: Optional[str]) -> pd.DataFrame:
    """The columns of the design as text: group, replicate ('' if none), batch ('' if none). Missing values stay missing."""
    table = pd.DataFrame(index=obs.index)
    for name, col in (('group', group), ('replicate', replicate), ('batch', batch)):
        if col is None:
            table[name] = ''
        else:
            table[name] = obs[col].astype(object).map(lambda v: None if pd.isna(v) else str(v))
    return table


def summarise(values: np.ndarray, design: pd.DataFrame, group_order: Sequence[str], min_cells: int = 10) -> SuperSummary:
    """Two-level means. Cells -> mean per group x replicate x batch -> mean per group x replicate -> mean per group.

    Without a replicate column only the marker level is given: batches are technical, so there is no n, mean or SD.
    """
    frame = design.assign(value=np.asarray(values, dtype=float)).dropna(subset=['group', 'replicate', 'batch', 'value'])
    points = (frame.groupby(['group', 'replicate', 'batch'], sort=True)['value']
              .agg(value='mean', n_cells='size').reset_index())
    dropped = points[points['n_cells'] < min_cells]
    points = points[points['n_cells'] >= min_cells].reset_index(drop=True)

    has_replicates = bool((points['replicate'] != '').any())
    if has_replicates:
        reps = points.groupby(['group', 'replicate'], sort=True)['value'].mean().reset_index()
        groups = reps.groupby('group')['value'].agg(n='size', mean='mean', sd='std')
        groups.loc[groups['n'] < 3, 'sd'] = np.nan
    else:
        reps = pd.DataFrame(columns=['group', 'replicate', 'value'])
        groups = pd.DataFrame(columns=['n', 'mean', 'sd'])
    present = [g for g in group_order if g in set(points['group'])]
    groups = groups.reindex(present)
    return SuperSummary(points, reps, groups, dropped.reset_index(drop=True))


def replicate_markers(points: pd.DataFrame) -> Dict[tuple, str]:
    """Marker shape for each (group, replicate).

    A replicate seen in several groups (e.g. a donor) keeps one shape everywhere. If every replicate belongs to one group
    only, shapes just number the replicates within each group.
    """
    pairs = points[['group', 'replicate']].drop_duplicates()
    nested = not pairs['replicate'].duplicated().any()
    if nested:
        position = pairs.sort_values(['group', 'replicate']).groupby('group').cumcount()
        return {(g, r): MARKERS[position[i] % len(MARKERS)] for i, g, r in pairs.itertuples()}
    shape = {r: MARKERS[i % len(MARKERS)] for i, r in enumerate(sorted(pairs['replicate'].unique()))}
    return {(g, r): shape[r] for g, r in zip(pairs['group'], pairs['replicate'])}


def violin_outline(values: np.ndarray, n_grid: int = 80):
    """(y, half-width scaled to 1) of a violin, computed from all the values and limited to their range.

    Returns None when there are too few distinct values for a density.
    """
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if len(values) < 3 or np.ptp(values) == 0:
        return None
    y = np.linspace(values.min(), values.max(), n_grid)
    density = gaussian_kde(values)(y)
    return y, density / density.max()


def colour_by(design: pd.DataFrame) -> str:
    """Which design column colours the cells and markers: the batch, else the replicate."""
    return 'batch' if (design['batch'] != '').any() else 'replicate'


def draw(ax: matplotlib.axes.Axes, values, design: pd.DataFrame, group_order: Sequence[str], colours: Dict[str, str],
         violins: bool, min_cells: int = 10, cells: bool = True, connect: bool = False, seed: int = 0) -> SuperSummary:
    """Draw one panel. `colours` maps batch (or replicate, without batches) to a colour.

    Every group has one position on the x axis: the batches are overlaid there (cells, or violin outlines in their
    colours). `connect` joins the group means of neighbouring groups with a thin grey line, as a guide for the eye.
    """
    summary = summarise(values, design, group_order, min_cells)
    order: List[str] = list(group_order)          # the same positions in every panel; groups without data stay empty
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(order, fontsize=5)
    ax.set_xlim(-0.6, len(order) - 0.4)
    ax.tick_params(axis='x', length=0)
    if summary.groups.empty:
        ax.text(0.5, 0.5, f'no group with {min_cells}+ cells', ha='center', va='center', transform=ax.transAxes)
        return summary
    key = colour_by(design)
    frame = design.assign(value=np.asarray(values, dtype=float)).dropna()
    kept = pd.MultiIndex.from_frame(summary.points[['group', 'replicate', 'batch']])
    frame = frame[pd.MultiIndex.from_frame(frame[['group', 'replicate', 'batch']]).isin(kept)]
    rng = np.random.default_rng(seed)
    markers = replicate_markers(summary.points) if len(summary.replicates) else {}

    for x, group in enumerate(order):
        here = frame[frame['group'] == group]
        levels = sorted(here[key].unique())
        # the markers of the batches sit slightly side by side so that equal values stay visible
        offset = dict(zip(levels, (np.arange(len(levels)) - (len(levels) - 1) / 2) * 0.16))
        for lv in levels if cells else []:
            vals = here.loc[here[key] == lv, 'value'].to_numpy()
            colour = colours.get(lv, SINGLE_COLOUR)
            if violins:
                outline = violin_outline(vals)
                if outline is None:
                    ax.hlines(np.median(vals), x - 0.2, x + 0.2, color=colour, linewidth=0.6)
                    continue
                y, half = outline
                ax.plot(np.concatenate([x - 0.4 * half, (x + 0.4 * half)[::-1], [x - 0.4 * half[0]]]),
                        np.concatenate([y, y[::-1], [y[0]]]), color=colour, linewidth=0.5, alpha=0.9, zorder=1)
            else:
                ax.scatter(x + rng.uniform(-0.3, 0.3, len(vals)), vals, s=1.2, color=colour, alpha=0.3, linewidths=0,
                           rasterized=True, zorder=1)
        if group not in summary.groups.index:
            continue
        stats = summary.groups.loc[group]
        if pd.notna(stats['mean']):
            ax.hlines(stats['mean'], x - 0.24, x + 0.24, color='#222222', linewidth=0.7, zorder=3)
            if pd.notna(stats['sd']):
                ax.errorbar(x, stats['mean'], yerr=stats['sd'], color='#222222', linewidth=0.5, capsize=1.5,
                            capthick=0.5, zorder=3)
        for row in summary.points[summary.points['group'] == group].itertuples():
            lv = getattr(row, key)
            ax.scatter(x + offset.get(lv, 0), row.value, s=13, marker=markers.get((group, row.replicate), 'o'),
                       color=colours.get(lv, SINGLE_COLOUR), edgecolors='white', linewidths=0.3, zorder=4, clip_on=False)

    if connect:
        means = summary.groups['mean'].reindex(order).to_numpy(dtype=float)     # NaN breaks the line
        ax.plot(range(len(order)), means, color='#a9a7b0', linewidth=0.5, zorder=2)
    # n is written only where it is not 1
    for x, n in enumerate(summary.groups['n'].reindex(order)):
        if pd.notna(n) and n != 1:
            ax.text(x, 1.0, f'n={int(n)}', transform=ax.get_xaxis_transform(), ha='center', va='bottom', fontsize=4.5,
                    clip_on=False)
    return summary


def footnote(design: pd.DataFrame, summaries: Sequence[SuperSummary], replicate: Optional[str], batch: Optional[str],
             violins: bool, cells: bool = True, connect: bool = False) -> str:
    """A short key, written under every SuperPlot figure."""
    parts = []
    if cells:
        parts.append('Outlines: all cells' if violins else 'Small points: cells')
    if replicate:
        parts.append(f'Dots: mean of each {replicate}' + (f' x {batch}' if batch and batch != replicate else ''))
        parts.append(f'Bar: mean over {replicate} values')
        parts.append('n = 1 unless marked (no biological replication); SD only for n >= 3; no tests')
        if batch and batch != replicate and any(
                s.points.groupby(['group', 'replicate'])['batch'].nunique().gt(1).any() for s in summaries if len(s.points)):
            parts.append(f'one {replicate} in several {batch} values is a technical repeat')
        if connect:
            parts.append('grey line: guide between means, not a time course')
    else:
        parts.append(f'Dots: mean of each {batch} (technical; no replicate column, so no n, mean or SD)')
    parts.append('blank: too few cells')
    return '. '.join(p if p.startswith('n ') else p[0].upper() + p[1:] for p in parts) + '.'


def legend_handles(colours: Dict[str, str]):
    """Legend entries for the batch (or replicate) colours."""
    return [Line2D([], [], marker='o', linestyle='', markersize=4, markeredgewidth=0, color=c, label=k)
            for k, c in colours.items()]
