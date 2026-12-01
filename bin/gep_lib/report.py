"""The interactive HTML report of one analysis run: a single self-contained file (plotly.js inside, works offline).
plotly.js and the data are stored gzip-compressed; the browser unpacks them (DecompressionStream, browsers from 2023).

The numbers come from the same functions and tables as the static figures. This module only turns them into JSON for
`templates/report.js` and fills `templates/report.html.j2`. No cell barcodes are written; the file does hold per-cell
values for a (sub)sample of cells, so treat it as data when sharing it.

plotly and jinja2 are imported when the report is written, so the rest of the analysis runs without them.
"""
from __future__ import annotations

import base64
import gzip
import json
import re
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence

import anndata as ad
import matplotlib as mpl
import numpy as np
import pandas as pd
import seaborn as sb

from . import superplot
from .blocks import block_order, cluster_blocks
from .dotplot import dot_values, scale_genes
from .enrich import top_terms
from .figures import _sorted_categories, stored_palette, superplot_colours, superplot_scopes
from .io import gep_columns, gep_number
from .style import DARKPUR, DEEPPUR, EMBEDDING_LOW, RAMP, categorical_palette

TEMPLATES = Path(__file__).resolve().parent / 'templates'
# display limits of the report (not analysis thresholds)
MAX_LEVELS = 100                 # categorical columns with more values than this cannot be coloured usefully
MIN_PER_GROUP = 200              # cells every cluster keeps in the subsample, where the total allows
PANEL_GENES = 3                  # genes per GEP shown on maps (the genes gep_analysis.py prepares expression for)
TABLE_GENES = 50                 # genes per GEP listed in the GEP explorer
GROUPS = ('Design', 'Cell identity', 'Clusterings', 'GEP usage', 'QC metrics', 'Cell cycle', 'Technical', 'Other')
# light mode matches the static figures; in dark mode zero is dim and high values bright, so they still stand out
RAMPS = {'light': {'embedding': [EMBEDDING_LOW, *RAMP], 'heatmap': ['#ffffff', *RAMP]},
         'dark': {'embedding': ['#3b3844', '#4a2d70', '#6f36b0', '#993bff', '#ba82ff', '#f1e6ff'],
                  'heatmap': ['#1d1b22', '#3b2459', '#6f36b0', '#993bff', '#ba82ff', '#f1e6ff']}}
MISSING = {'light': '#d9d8dd', 'dark': '#55525c'}

_PATTERNS = (   # first match wins
    ('GEP usage', r'^gep_\d+$'),
    ('Clusterings', r'cluster|leiden|louvain'),
    ('Cell cycle', r'^phase$|s_score|g2m|cell_?cycle|^cc_'),
    ('Cell identity', r'ctype|cell_?type|celltype|tissue|annotation|lineage'),
    ('QC metrics', r'n_genes|n_counts|total_counts|pct_|gene_count|tscp|mread|umi|mito|ribo|doublet|scdblfinder|vaeda|'
                   r'outlier|cellbender|cell_probability|log1p_'),
    ('Technical', r'well|barcode|bc\d|sublib|library|lane|flowcell|index|chemistry'),
    ('Design', r'^age|sample|donor|animal|pool|plate|batch|replicate|sex|genotype|condition|treatment|stage|time_?point'),
)


# --- small helpers ----------------------------------------------------------------------------------------------
def clean_label(text) -> str:
    """Names written with matplotlib maths ('$Cd4^+$') as plain text, with no characters plotly reads as markup."""
    out = str(text).replace('^+', '⁺').replace('^{+}', '⁺').replace('^-', '⁻').replace('^{-}', '⁻')
    out = re.sub(r'\$([^$]*)\$', r'\1', out)
    return out.replace('<', '‹').replace('>', '›')


def _hex(colour) -> str:
    """Any colour matplotlib accepts ('tab:blue', 'C1', '0.5') as '#rrggbb', which the browser also understands."""
    return mpl.colors.to_hex(colour)


def _numbers(values, digits: int = 3) -> list:
    """Floats rounded to `digits` significant figures, with None for missing values (JSON has no NaN)."""
    return [None if not np.isfinite(v) else float(f'{v:.{digits}g}') for v in np.asarray(values, dtype=float)]


def _matrix(frame) -> list:
    return [_numbers(row) for row in np.asarray(frame, dtype=float)]


def subsample(labels: pd.Series, max_cells: int, seed: int = 0) -> np.ndarray:
    """Positions of at most `max_cells` cells, in random order (so no group is drawn on top of another). Every group
    keeps up to an equal share first (at least one cell), so rare groups survive; the rest are taken in proportion."""
    rng = np.random.default_rng(seed)
    n = len(labels)
    if max_cells <= 0 or n <= max_cells:
        return rng.permutation(n)
    codes = pd.factorize(labels.astype(str))[0]
    sizes = np.bincount(codes)
    floor = np.minimum(sizes, max(1, min(MIN_PER_GROUP, max_cells // len(sizes))))
    rest = sizes - floor
    extra = np.floor(rest * max(max_cells - floor.sum(), 0) / max(rest.sum(), 1)).astype(int)
    take = floor + np.minimum(extra, rest)
    chosen = np.concatenate([rng.choice(np.flatnonzero(codes == i), size=k, replace=False) for i, k in enumerate(take)])
    return rng.permutation(chosen)


# --- obs columns ------------------------------------------------------------------------------------------------
def classify_obs(obs: pd.DataFrame, design: Sequence[Optional[str]] = ()) -> tuple:
    """({column: (group, 'num' | 'cat')}, [(left-out column, why)]). `design` columns (age, replicate, batch) are
    placed under Design whatever they are called."""
    kept, left_out = {}, []
    for col in obs.columns:
        values = obs[col]
        n_unique = values.nunique(dropna=True)
        numeric = pd.api.types.is_numeric_dtype(values) and not pd.api.types.is_bool_dtype(values)
        if re.match(r'^GEP_\d+$', col):     # the GEP explorer needs every one, even if it never varies
            kept[col] = ('GEP usage', 'num')
            continue
        if n_unique <= 1:
            left_out.append((col, 'one value only'))
            continue
        if not numeric and n_unique > MAX_LEVELS:
            left_out.append((col, f'{n_unique:,} different values'))
            continue
        name = col.lower()
        group = 'Design' if col in design else next((g for g, p in _PATTERNS if re.search(p, name)), 'Other')
        # numbered clusters stored as integers are labels, not amounts
        as_label = numeric and group in ('Clusterings', 'Design', 'Technical') and n_unique <= MAX_LEVELS \
            and pd.api.types.is_integer_dtype(values)
        kept[col] = (group, 'num' if numeric and not as_label else 'cat')
    order = {g: i for i, g in enumerate(GROUPS)}
    ranked = sorted(kept, key=lambda c: (order[kept[c][0]], gep_number(c) if kept[c][0] == 'GEP usage' else 0))
    return {c: kept[c] for c in ranked}, left_out


def _category_colours(adata: ad.AnnData, col: str, categories: Sequence[str], palettes: Dict) -> List[str]:
    palette = palettes.get(col)
    if palette is None or not set(categories) <= set(palette):
        palette = stored_palette(adata, col) if hasattr(adata.obs[col], 'cat') else None
    if palette is None or not set(categories) <= set(palette):
        try:
            palette = categorical_palette(categories)
        except ValueError:      # more categories than distinct UCL colours (e.g. wells): colours cannot all differ clearly
            palette = dict(zip(categories, sb.color_palette('husl', len(categories)).as_hex()))
    return [_hex(palette[c]) for c in categories]


def _cells(adata, expr, genes, projection, columns, palettes, take) -> dict:
    xy = np.asarray(adata.obsm[projection if projection in adata.obsm else f'X_{projection}'])[take, :2]
    cols = {}
    for col, (group, kind) in columns.items():
        values = adata.obs[col]
        if kind == 'num':
            cols[col] = {'group': group, 'type': 'num', 'values': _numbers(values.to_numpy(dtype=float)[take], 4)}
            continue
        as_text = values.astype(object).map(lambda v: None if pd.isna(v) else str(v))
        # missing values are set aside first: they cannot be sorted with text, and a nullable boolean cannot be compared
        cats = [str(c) for c in _sorted_categories(values if hasattr(values, 'cat') else as_text.dropna())]
        codes = pd.Categorical(as_text, categories=cats).codes
        cols[col] = {'group': group, 'type': 'cat', 'codes': [int(c) for c in codes[take]],
                     'categories': [clean_label(c) for c in cats],
                     'colours': _category_colours(adata, col, cats, palettes)}
    expression = {}
    for gene in genes:
        values = expr[:, gene].X
        values = np.asarray(values.todense() if hasattr(values, 'todense') else values).ravel()
        expression[gene] = _numbers(values[take])
    label = re.sub(r'^X_', '', projection)
    return {'x': _numbers(xy[:, 0], 4), 'y': _numbers(xy[:, 1], 4), 'columns': cols, 'expression': expression,
            'axis': label}


# --- GEPs -------------------------------------------------------------------------------------------------------
def _geps(all_geps, shown, use, top, scores, results, expr, adata, top_terms_n) -> dict:
    out = {}
    detected = np.asarray((expr.X > 0).sum(axis=0)).ravel() / expr.n_obs * 100 if expr is not None else None
    names = list(expr.var_names) if expr is not None else []
    for gep in all_geps:
        col = f'GEP_{gep}'
        genes = []
        for gene in list(top[col])[:TABLE_GENES]:
            score = float(scores.loc[gene, col]) if gene in scores.index else np.nan
            genes.append([gene, _numbers([score])[0],
                          round(float(detected[names.index(gene)]), 1) if gene in names else None])
        terms = {}
        for name, table in results.items():
            wide = top_terms(table, gep, top_terms_n)
            terms[name] = [] if wide.empty else [[clean_label(t), _numbers([v])[0]] for t, v in wide.iloc[0].items()]
        row = use.loc[gep]
        out[str(gep)] = {'genes': genes, 'terms': terms, 'shown': gep in shown,
                         'median': _numbers([row['max_cluster_median']])[0], 'cluster': clean_label(row['cluster']),
                         'cells': int(row['cells_above_cutoff'])}
    return out


# --- SuperPlots -------------------------------------------------------------------------------------------------
def _super_panel(values, design, order, colours, min_cells, outlines: bool) -> list:
    """One entry per group: violin outlines (from every cell), replicate markers, mean and SD."""
    summary = superplot.summarise(values, design, order, min_cells)
    key = superplot.colour_by(design)
    markers = superplot.replicate_markers(summary.points) if len(summary.replicates) else {}
    frame = design.assign(value=np.asarray(values, dtype=float)).dropna()
    kept = set(summary.points[['group', 'replicate', 'batch']].itertuples(index=False, name=None))
    shapes = dict(zip(superplot.MARKERS, ('circle', 'triangle-up', 'square', 'diamond', 'triangle-down', 'cross', 'x',
                                           'triangle-left', 'triangle-right', 'hexagon')))
    panel = []
    for group in order:
        here = frame[frame['group'] == group]
        levels = sorted({getattr(r, key) for r in summary.points[summary.points['group'] == group].itertuples()})
        offset = dict(zip(levels, (np.arange(len(levels)) - (len(levels) - 1) / 2) * 0.16))
        violins = []
        for level in levels if outlines else []:
            in_kept = np.array([t in kept for t in here[['group', 'replicate', 'batch']].itertuples(index=False, name=None)],
                               dtype=bool)
            subset = here[(here[key] == level).to_numpy() & in_kept]
            outline = superplot.violin_outline(subset['value'].to_numpy())
            if outline is not None:
                violins.append({'c': colours[level], 'y': _numbers(outline[0]), 'w': _numbers(outline[1])})
        points = [{'o': float(round(offset[getattr(r, key)], 3)), 'y': _numbers([r.value])[0], 'c': colours[getattr(r, key)],
                   's': shapes[markers.get((group, r.replicate), 'o')], 'replicate': clean_label(r.replicate),
                   'batch': clean_label(r.batch), 'n': int(r.n_cells)}
                  for r in summary.points[summary.points['group'] == group].itertuples()]
        stats = summary.groups.loc[group] if group in summary.groups.index else None
        panel.append({'violins': violins, 'points': points,
                      'mean': None if stats is None else _numbers([stats['mean']])[0],
                      'sd': None if stats is None else _numbers([stats['sd']])[0],
                      'n': None if stats is None or pd.isna(stats['n']) else int(stats['n'])})
    return panel


def _superplots(adata, geps, age, replicate, batch, group_col, cutoff, min_cells) -> Optional[dict]:
    if not (replicate or batch):
        return None
    design = superplot.design_table(adata.obs, age, replicate, batch)
    order = [str(c) for c in _sorted_categories(adata.obs[age]) if str(c) in set(design['group'].dropna())]
    scopes = superplot_scopes(adata, group_col, min_cells)
    colours = {k: _hex(v) for k, v in superplot_colours(design, adata, batch or replicate).items()}
    data = {}
    for gep in geps:
        usage = adata.obs[f'GEP_{gep}'].to_numpy(dtype=float)
        above = np.where(np.isnan(usage), np.nan, usage > cutoff)
        data[str(gep)] = [
            {'usage': _super_panel(usage[mask], design[mask], order, colours, min_cells, outlines=True),
             'fraction': _super_panel(above[mask], design[mask], order, colours, min_cells, outlines=False)}
            for _, mask in scopes]
    return {'groups': [clean_label(g) for g in order], 'scopes': [clean_label(s) for s, _ in scopes], 'data': data,
            'legend': [[clean_label(level), colour] for level, colour in colours.items()],
            'legend_title': batch if superplot.colour_by(design) == 'batch' else replicate,
            'replicate': replicate, 'batch': batch}


# --- heatmaps and dot plot --------------------------------------------------------------------------------------
def _heatmaps(adata, clusters, age, group_col, palettes, tables) -> dict:
    blocks = cluster_blocks(adata, clusters, group_col)
    ages = [str(c) for c in _sorted_categories(adata.obs[age])]
    age_colours = {clean_label(a): _hex(palettes[age][a]) for a in ages if a in palettes.get(age, {})}
    by_cluster, by_age, grid, genes = (tables[k] for k in ('by_cluster', 'by_age', 'cluster_age', 'genes'))

    out = {'age_colours': age_colours,
           'by_cluster': {'rows': [clean_label(r) for r in by_cluster.index],
                          'blocks': [clean_label(blocks[r]) for r in by_cluster.index],
                          'geps': [int(g) for g in by_cluster.columns], 'z': _matrix(by_cluster)}}
    split = [str(i).split(' | ', 1) if group_col else ['', str(i)] for i in by_age.index]
    out['by_age'] = {'rows': [clean_label(a) for _, a in split], 'blocks': [clean_label(b) for b, _ in split],
                     'geps': [int(g) for g in by_age.columns], 'z': _matrix(by_age)}
    names = list(dict.fromkeys(grid.index.get_level_values(0)))
    out['cluster_age'] = {'clusters': [clean_label(c) for c in names],
                          'blocks': [clean_label(blocks[c]) for c in names],
                          'ages': [clean_label(a) for a in ages],
                          'geps': [{'gep': int(g), 'z': _matrix(grid[g].unstack().reindex(index=names, columns=ages))}
                                   for g in grid.columns]}
    out['genes'] = None
    if genes:
        top = pd.concat(genes.values(), axis=1).max(axis=1)
        scale = top.replace(0, np.nan)
        out['genes'] = {'genes': list(top.index), 'max': _numbers(top), 'ages': [clean_label(a) for a in ages],
                        'scopes': [{'name': clean_label(s), 'z': _matrix(t.div(scale, axis=0)), 'raw': _matrix(t)}
                                   for s, t in genes.items()]}
    return out


def _dotplot(logn, clusters, group_col, markers) -> Optional[dict]:
    if not markers:
        return None
    rows = list(markers)
    genes = [g for r in rows for g in markers[r]]
    if not genes:
        return None
    pct, mean = dot_values(logn, clusters, rows, genes)
    blocks = cluster_blocks(logn, clusters, group_col)
    return {'rows': [clean_label(r) for r in rows], 'row_blocks': [clean_label(blocks[r]) for r in rows],
            'genes': genes, 'gene_blocks': [clean_label(blocks[r]) for r in rows for _ in markers[r]],
            'pct': _matrix(pct), 'scaled': _matrix(scale_genes(mean)), 'mean': _matrix(mean)}


# --- overview ---------------------------------------------------------------------------------------------------
def _overview(adata, clusters, age, replicate, batch, group_col, geps, shown, cutoff, take) -> dict:
    ages = [str(c) for c in _sorted_categories(adata.obs[age])]
    obs_age = adata.obs[age].astype(str)
    tables, warnings = [], []
    header, rows = [age, 'cells'], [[a, int((obs_age == a).sum())] for a in ages]
    if replicate:
        counts = adata.obs[replicate].groupby(obs_age).nunique()
        header.append(f'biological replicates ({replicate})')
        rows = [r + [int(counts.get(r[0], 0))] for r in rows]
        single = [a for a in ages if counts.get(a, 0) < 2]
        if single:
            warnings.append(f'No biological replication (one {replicate} only) for: {", ".join(single)}.')
    else:
        warnings.append('No replicate column was given, so no group has an n, mean or SD.')
    if batch:
        header.append(f'batches ({batch})')
        known = adata.obs[batch].notna()
        found = adata.obs.loc[known, batch].astype(str).groupby(obs_age[known]).unique()
        rows = [r + [', '.join(sorted(found.get(r[0], [])))] for r in rows]
        one = found.map(len).eq(1)
        if one.any() and adata.obs[batch].nunique() > 1:
            warnings.append(f'Only one {batch} for: {", ".join(a for a in ages if one.get(a, False))}. For these, a '
                            f'difference between groups cannot be told apart from a {batch} effect.')
    tables.append({'title': f'Cells by {age}', 'header': header, 'rows': rows})
    if group_col:
        counts = adata.obs[group_col].astype(str).value_counts()
        tables.append({'title': f'Cells by {group_col}', 'header': [group_col, 'cells'],
                       'rows': [[clean_label(b), int(counts.get(b, 0))] for b in block_order(adata, group_col)]})
    left_out = [g for g in geps if g not in shown]
    if left_out:
        warnings.append(f'GEP {", ".join(map(str, left_out))} not in use (median usage <= {cutoff} in every cluster): '
                        'left out of the heatmaps and SuperPlots. They are listed under GEP explorer.')
    facts = [['Cells', f'{adata.n_obs:,}'], ['Cells in the interactive maps', f'{len(take):,}'],
             ['GEPs', f'{len(geps)} ({len(shown)} in use)'], ['Clusters', f'{adata.obs[clusters].nunique()} ({clusters})']]
    return {'facts': facts, 'tables': tables, 'warnings': warnings}


# --- the report -------------------------------------------------------------------------------------------------
def build_payload(adata, *, expr, logn, geps, shown, use, top, scores, results, tables, markers, palettes, projection,
                  summary_cols, clusters, age, replicate, batch, group_col, cutoff, min_cells=10, max_cells=30000,
                  top_terms_n=10) -> dict:
    """Everything the report shows, as JSON-ready values.

    `geps` are all GEP numbers and `shown` those in use; `expr` holds log-normalised values of the top genes; `logn`
    the log-normalised values of all genes (for the dot plot); `tables` the heatmap tables returned by the figure
    functions (`by_cluster`, `by_age`, `cluster_age`, `genes`); `markers` the dot plot's genes per cluster.
    """
    take = subsample(adata.obs[clusters], max_cells)
    columns, excluded = classify_obs(adata.obs, (age, replicate, batch))
    gene_names = [g for g in dict.fromkeys(g for gep in geps for g in list(top[f'GEP_{gep}'])[:PANEL_GENES]) if g in expr.var_names]
    summary = [c for c in summary_cols if c in columns]
    return {
        'ramps': RAMPS, 'missing': MISSING, 'accent': {'light': DARKPUR, 'dark': '#ba82ff'}, 'deep': DEEPPUR,
        'cutoff': cutoff, 'min_cells': min_cells, 'shown': [int(g) for g in shown], 'all': [int(g) for g in geps],
        'projection_columns': summary, 'cluster_column': clusters,
        'cells': _cells(adata, expr, gene_names, projection, columns, palettes, take),
        'geps': _geps(geps, shown, use, top, scores, results,
                      logn[:, [g for g in dict.fromkeys(g for gep in geps for g in list(top[f'GEP_{gep}'])[:TABLE_GENES])
                               if g in logn.var_names]], adata, top_terms_n),
        'super': _superplots(adata, shown, age, replicate, batch, group_col, cutoff, min_cells),
        'heatmaps': _heatmaps(adata, clusters, age, group_col, palettes, tables),
        'dotplot': _dotplot(logn, clusters, group_col, markers),
        'dotplot_note': ('Differential expression was skipped (fewer than two clusters large enough).' if markers is None
                         else 'No cluster has significant marker genes.'),
        'overview': _overview(adata, clusters, age, replicate, batch, group_col, geps, shown, cutoff, take),
        'excluded': [[c, why] for c, why in excluded],
        'subsampled': bool(len(take) < adata.n_obs),
    }


def pack(text: str) -> str:
    """Text as base64 of its gzip, for a script element the browser unpacks (mtime 0: same input, same output)."""
    return base64.b64encode(gzip.compress(text.encode('utf-8'), 9, mtime=0)).decode('ascii')


def render(payload: dict, title: str, record: Optional[dict] = None) -> str:
    """The HTML page for a payload; `record` is the analysis call record (analysis_call.json) shown under Methods."""
    import jinja2
    from plotly.offline import get_plotlyjs

    env = jinja2.Environment(loader=jinja2.FileSystemLoader(TEMPLATES), autoescape=True, trim_blocks=True,
                             lstrip_blocks=True)
    data = json.dumps(payload, separators=(',', ':'), allow_nan=False)
    read = lambda name: (TEMPLATES / name).read_text(encoding='utf-8')          # noqa: E731
    return env.get_template('report.html.j2').render(
        title=title, created=time.strftime('%Y-%m-%d %H:%M'), payload=payload, record=record or {}, data=pack(data),
        css=read('report.css'), base_js=read('base.js'), report_js=read('report.js'), plotly_js=pack(get_plotlyjs()))


def write_report(path, adata, *, title: str, record_file=None, **inputs) -> Path:
    """Build and write the report; returns the path. `inputs` are the arguments of `build_payload`."""
    path = Path(path)
    record = json.loads(Path(record_file).read_text()) if record_file and Path(record_file).exists() else None
    partial = path.with_name(path.name + '.part')
    try:
        partial.write_text(render(build_payload(adata, **inputs), title, record), encoding='utf-8')
        partial.replace(path)
    finally:
        partial.unlink(missing_ok=True)
    return path
