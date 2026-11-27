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
         violins: bool, min_cells: int = 10, cells: bool = True, seed: int = 0) -> SuperSummary:
    """Draw one panel. `colours` maps batch (or replicate, without batches) to a colour."""
    summary = summarise(values, design, group_order, min_cells)
    order: List[str] = list(group_order)          # the same positions in every panel; groups without data stay empty
    if summary.groups.empty:
        ax.axis('off')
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
        width = 0.8 / max(len(levels), 1)                     # one slot per batch, side by side
        slot = {lv: x - 0.4 + width * (i + 0.5) for i, lv in enumerate(levels)}
        for lv in levels if cells else []:
            vals = here.loc[here[key] == lv, 'value'].to_numpy()
            colour = colours.get(lv, SINGLE_COLOUR)
            if violins:
                outline = violin_outline(vals)
                if outline is None:
                    ax.hlines(np.median(vals), slot[lv] - width / 2.5, slot[lv] + width / 2.5, color=colour, linewidth=1)
                    continue
                y, half = outline
                ax.fill_betweenx(y, slot[lv] - half * width / 2.2, slot[lv] + half * width / 2.2, color=colour,
                                 alpha=0.35, linewidth=0)
            else:
                ax.scatter(slot[lv] + rng.uniform(-width / 2.5, width / 2.5, len(vals)), vals, s=1.5, color=colour,
                           alpha=0.45, linewidths=0, rasterized=True, zorder=1)
        if group not in summary.groups.index:
            continue
        for row in summary.points[summary.points['group'] == group].itertuples():
            lv = getattr(row, key)
            ax.scatter(slot.get(lv, x), row.value, s=26, marker=markers.get((group, row.replicate), 'o'),
                       color=colours.get(lv, SINGLE_COLOUR), edgecolors='black', linewidths=0.6, zorder=3,
                       clip_on=False)
        stats = summary.groups.loc[group]
        if pd.notna(stats['mean']):
            ax.hlines(stats['mean'], x - 0.42, x + 0.42, color='black', linewidth=1.2, zorder=4)
            if pd.notna(stats['sd']):
                ax.errorbar(x, stats['mean'], yerr=stats['sd'], color='black', linewidth=0.8, capsize=2, zorder=4)

    ax.set_xticks(range(len(order)))
    n = summary.groups['n'].reindex(order)
    ax.set_xticklabels([_tick(g, n[g]) for g in order], rotation=0, fontsize=5)
    ax.set_xlim(-0.6, len(order) - 0.4)
    ax.tick_params(axis='x', length=0)
    return summary


def _tick(group: str, n) -> str:
    if pd.isna(n):
        return group
    return f'{group}\nn={int(n)}' + ('*' if n < 2 else '')


def footnote(design: pd.DataFrame, summaries: Sequence[SuperSummary], replicate: Optional[str], batch: Optional[str],
             violins: bool, cells: bool = True) -> str:
    """What the symbols mean, written under every SuperPlot figure."""
    parts = []
    if cells:
        parts.append('violins: all cells' if violins else 'small points: cells')
    if replicate:
        parts.append(f'large markers: mean of each {replicate}' + (f' x {batch}' if batch else ''))
        parts.append(f'bar: mean over {replicate} values (n counts {replicate} values); SD only for n >= 3; no tests')
        if any((s.groups['n'] < 2).any() for s in summaries if len(s.groups)):
            parts.append('* one replicate: no biological replication')
        if batch and batch != replicate and any(
                s.points.groupby(['group', 'replicate'])['batch'].nunique().gt(1).any() for s in summaries if len(s.points)):
            parts.append(f'one {replicate} in several {batch} values is a technical repeat')
    else:
        parts.append(f'large markers: mean of each {batch} (technical; no replicate column given, so no n, mean or SD)')
    parts.append('empty position: too few cells')
    return '; '.join(parts) + '.'


def legend_handles(colours: Dict[str, str]):
    """Legend entries for the batch (or replicate) colours."""
    return [Line2D([], [], marker='o', linestyle='', markersize=4, color=c, label=k) for k, c in colours.items()]
