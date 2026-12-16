"""The parts every report page shares: a single self-contained HTML file (plotly.js inside, works offline).
plotly.js and the data are stored gzip-compressed; the browser unpacks them (DecompressionStream, browsers from 2023).

The pages (clusters_page.py, programmes_page.py, qc.py) build their payloads; this module holds the per-cell maps, the
obs column groups, the colours and render_page. No cell barcodes are written; a file does hold per-cell values for a
(sub)sample of cells, so treat it as data when sharing it.

plotly and jinja2 are imported when the report is written, so the rest of the analysis runs without them.
"""
from __future__ import annotations

import base64
import gzip
import json
import logging
import re
import shlex
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence

import anndata as ad
import matplotlib as mpl
import numpy as np
import pandas as pd
import seaborn as sb

from .summaries import _sorted_categories, colour_limit, gep_number, stored_palette
from .style import DARKPUR, DEEPPUR, EMBEDDING_LOW, RAMP, categorical_palette  # noqa: F401 - DARKPUR, DEEPPUR: pages

log = logging.getLogger(__name__)

TEMPLATES = Path(__file__).resolve().parent / 'templates'
# display limits of the report (not analysis thresholds)
MAX_LEVELS = 100                 # categorical columns with more values than this cannot be coloured usefully
MIN_PER_GROUP = 200              # cells every cluster keeps in the subsample, where the total allows
GROUPS = ('Design', 'Cell identity', 'Clusterings', 'GEP usage', 'QC metrics', 'Cell cycle', 'Technical', 'Other')
# light mode matches the static figures; in dark mode zero is dim and high values bright, so they still stand out
RAMPS = {'light': {'embedding': [EMBEDDING_LOW, *RAMP], 'heatmap': ['#ffffff', *RAMP]},
         'dark': {'embedding': ['#3b3844', '#4a2d70', '#6f36b0', '#993bff', '#ba82ff', '#f1e6ff'],
                  'heatmap': ['#1d1b22', '#3b2459', '#6f36b0', '#993bff', '#ba82ff', '#f1e6ff']}}
MISSING = {'light': '#d9d8dd', 'dark': '#55525c'}

_PATTERNS = (   # first match wins
    ('GEP usage', r'^gep_(.+_)?\d+$'),
    ('Clusterings', r'cluster|leiden|louvain'),
    ('Cell cycle', r'^phase$|s_score|g2m|cell_?cycle|^cc_'),
    ('Cell identity', r'ctype|cell_?type|celltype|tissue|annotation|lineage'),
    ('QC metrics', r'n_genes|n_counts|total_counts|pct_|gene_count|tscp|mread|umi|mito|ribo|doublet|scdblfinder|vaeda|'
                   r'outlier|cellbender|cell_probability|log1p_'),
    ('Technical', r'well|barcode|bc\d|sublib|library|lane|flowcell|index|chemistry'),
    ('Design', r'^age|sample|donor|animal|pool|plate|batch|replicate|sex|genotype|condition|treatment|stage|'
               r'time_?point'),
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
        if re.match(r'^GEP_(.+_)?\d+$', col):     # the GEP explorer needs every one, even if it never varies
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
        except ValueError:      # more categories than distinct UCL colours (e.g. wells): they cannot all differ clearly
            palette = dict(zip(categories, sb.color_palette('husl', len(categories)).as_hex(), strict=True))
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
    expression, limits = {}, {}
    for gene in genes:
        values = expr[:, gene].X
        values = np.asarray(values.todense() if hasattr(values, 'todense') else values).ravel()
        expression[gene] = _numbers(values[take])
        limit = colour_limit(values)          # from every cell, as in the static figures
        limits[gene] = None if limit is None else _numbers([limit])[0]
    label = re.sub(r'^X_', '', projection)
    return {'x': _numbers(xy[:, 0], 4), 'y': _numbers(xy[:, 1], 4), 'columns': cols, 'expression': expression,
            'limits': limits, 'axis': label}


def _optional_tab(name: str, build, *args):
    """An optional tab's payload, or None (tab left out) if building it fails: the rest of the report still renders."""
    try:
        return build(*args)
    except Exception as e:                                          # noqa: BLE001 - any failure only drops the tab
        log.warning(f'{name} tab left out of the report: {type(e).__name__}: {e}')
        return None


def input_file(path, **details) -> dict:
    """One row of the Provenance tab's Inputs: the file's name and when it was last changed (the file a link points
    to: in a pipeline task, the time the earlier task wrote it). A folder: its newest file, or 'folder' if it holds
    none. 'not found' if the file is not there."""
    path = Path(path)
    try:
        stamp = path.stat().st_mtime
        if path.is_dir():                   # a folder: its newest file (the folder's own time is the staging time)
            files = [p.stat().st_mtime for p in path.rglob('*') if p.is_file()]
            stamp = max(files) if files else None
        modified = time.strftime('%Y-%m-%d %H:%M', time.localtime(stamp)) if stamp is not None else 'folder'
    except OSError:
        modified = 'not found'
    return {'path': path.name, 'modified': modified, **details}


REPO = Path(__file__).resolve().parents[2]       # the pipeline's own folder (bin/reports/report.py)
# a quoted path (it may hold spaces), then an unquoted one. A '/' starts a path unless it follows a word character, a
# dot, '~', '-' or another '/', or is the start of '//' (so https://... and ratios such as 1/3 stay); after ':' it does
# start one (-B /a:/b, PYTHONPATH=/a:/b, file:/a)
_QUOTED = re.compile(r"""(['"])(/[^'"]*)\1""")
_ABSOLUTE = re.compile(r"(?<![\w.~/-])(?<!:/)/(?!/)[^\s'\"=,;:]+")


def _local_path(text: str) -> str:
    """One path without its local folders: repo-relative for a file of the pipeline, else the file name."""
    path = Path(text)
    try:
        full = path.resolve()
        if full.exists():                       # a pipeline file (a relative path resolves against the working folder)
            return full.relative_to(REPO).as_posix()
    except (ValueError, OSError):
        pass
    return path.name or text


# a whole value that is a relative path with folders, ending in a file name with an extension
# (private/study/input.h5ad)
_RELATIVE = re.compile(r"^[^\s/:][^\s:]*/[^\s/:]+\.[A-Za-z0-9]+$")       # no ':' (URLs, file:, a:b lists)


def _path_part(text: str) -> str:
    """One command-line value without local folders: an absolute path, or a relative one with folders (not a URL),
    becomes repo-relative inside the pipeline, else its file name. Anything else stays."""
    if text.startswith('/') or ('/' in text and '://' not in text):
        return _local_path(text)
    return text


def safe_command(argv) -> str:
    """The report command for the Provenance tab: each argument (or the value after '=') without local folders
    (_path_part), quoted as a shell would need (shlex.join), so a path with spaces is one item."""
    out = []
    for arg in argv:
        key, eq, value = arg.partition('=') if arg.startswith('-') else ('', '', arg)
        out.append(f'{key}{eq}{_path_part(value)}' if eq or not key else arg)
    return shlex.join(out)


def _strip(value):
    """`value` with every absolute path replaced (_local_path), through lists and dicts."""
    if isinstance(value, str):
        if _RELATIVE.match(value):
            return _local_path(value)
        value = _QUOTED.sub(lambda m: m.group(1) + _local_path(m.group(2)) + m.group(1), value)
        return _ABSOLUTE.sub(lambda m: _local_path(m.group(0)), value)
    if isinstance(value, dict):
        return {k: _strip(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_strip(v) for v in value]
    return value


def no_local_paths(record: dict) -> dict:
    """The run record with no absolute local paths (Provenance tab): the commands, settings and input paths keep only
    the path inside the pipeline (e.g. bin/qc_report.py) or the file name."""
    out = dict(record)
    for key in ('command', 'command_as_typed', 'pipeline_command', 'settings', 'nextflow', 'inputs'):
        if key in out:
            out[key] = _strip(out[key])
    return out


def pack(text: str) -> str:
    """Text as base64 of its gzip, for a script element the browser unpacks (mtime 0: same input, same output)."""
    return base64.b64encode(gzip.compress(text.encode('utf-8'), 9, mtime=0)).decode('ascii')


def render_page(template: str, script: str, payload: dict, title: str, record: Optional[dict] = None,
                references: Optional[list] = None) -> str:
    """Any report page: `template` (extends base.html.j2) filled with the packed payload, the shared style and scripts,
    and the report's own script. `record` is the run record shown under Provenance; `references` the rows of
    references.cite() (shown under Provenance, or on their own tab when there are more than REF_TAB_MIN)."""
    import jinja2
    from plotly.offline import get_plotlyjs

    env = jinja2.Environment(loader=jinja2.FileSystemLoader(TEMPLATES), autoescape=True, trim_blocks=True,
                             lstrip_blocks=True)
    data = json.dumps(payload, separators=(',', ':'), allow_nan=False)
    read = lambda name: (TEMPLATES / name).read_text(encoding='utf-8')          # noqa: E731
    return env.get_template(template).render(
        title=title, created=time.strftime('%Y-%m-%d %H:%M'), payload=payload, record=no_local_paths(record or {}),
        data=pack(data),
        references=references or [], ref_tab=len(references or []) > REF_TAB_MIN,
        css=read('report.css'), base_js=read('base.js'), report_js=read('topometry_tab.js') + '\n' + read(script),
        plotly_js=pack(get_plotlyjs()))


REF_TAB_MIN = 8      # more references than this: they get their own tab

