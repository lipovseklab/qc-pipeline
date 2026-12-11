"""The QC report: payload parts for `templates/qc_report.html.j2` + `qc_report.js`, built by bin/qc_report.py and
rendered by `report.render_page`.

Tabs in pipeline order: Steps (funnel), CellBender, Doublets, Outliers, TopOMetry, Clusters, Methods, Provenance.
Every function takes plain tables (obs, 2-D embeddings), so it can be called with `adata.obs` or with cached tables.
No barcodes are written; per-nucleus values are kept for a sample of nuclei only (embeddings, violins). The outlier
rule itself is bin/core/outliers.py; this module only draws its labels and limits.
"""
from __future__ import annotations

from typing import Dict, Optional, Sequence

import numpy as np
import pandas as pd

from .figures import _sorted_categories
from .style import categorical_palette

EMBED_MAX = 20000          # nuclei drawn on embeddings (display limit)
VIOLIN_MAX = 600           # nuclei per cluster and metric in the outlier violins (display limit)
SEED = 0


def _sample(labels: pd.Series, n_max: int, seed: int = SEED) -> np.ndarray:
    """Positions of a sample of at most `n_max` nuclei, every group kept in proportion (at least 20 each)."""
    rng = np.random.default_rng(seed)
    if len(labels) <= n_max:
        return np.arange(len(labels))
    take = []
    codes = pd.Categorical(labels.astype(str)).codes
    for c in np.unique(codes):
        pos = np.flatnonzero(codes == c)
        k = min(len(pos), max(20, int(round(n_max * len(pos) / len(labels)))))
        take.append(rng.choice(pos, k, replace=False))
    return np.sort(np.concatenate(take))


def _cat(values: pd.Series, colours: Optional[Sequence[str]] = None) -> dict:
    """A categorical column as codes + categories + colours (stored colours reused when they match)."""
    values = values.astype('category') if not hasattr(values, 'cat') else values
    cats = _sorted_categories(values)
    codes = pd.Categorical(values.astype(str), categories=[str(c) for c in cats]).codes
    pal = (dict(zip(map(str, values.cat.categories), colours, strict=False))
           if colours is not None and len(colours) == len(values.cat.categories)
           else categorical_palette(map(str, cats)))
    return {'codes': codes.tolist(), 'categories': [str(c) for c in cats], 'colours': [pal[str(c)] for c in cats]}


def _xy(arr: np.ndarray, take: np.ndarray) -> dict:
    a = np.asarray(arr)[take, :2]
    return {'x': np.round(a[:, 0], 3).tolist(), 'y': np.round(a[:, 1], 3).tolist()}


# --- Doublets --------------------------------------------------------------------------------------------------------
def doublets(obs: pd.DataFrame, calls: Sequence[str], plate: str, well: str, emb: Optional[np.ndarray],
             take: np.ndarray) -> dict:
    """Doublet rates per plate and per well (the unit doublets form in), agreement between callers, and the calls
    on an embedding."""
    flag = {c: (obs[c].astype(str) == 'doublet') for c in calls if c in obs}
    by_plate = []
    for p, idx in obs.groupby(plate, observed=True).groups.items():
        row = {'plate': str(p), 'n': int(len(idx))}
        row.update({c: round(100 * float(f.loc[idx].mean()), 2) for c, f in flag.items()})
        by_plate.append(row)
    by_well = {}
    first = next(iter(flag), None)
    if first and well in obs:
        g = pd.DataFrame({'plate': obs[plate].astype(str), 'well': obs[well].astype(str), 'd': flag[first]})
        for p, d in g.groupby('plate'):
            t = d.groupby('well')['d'].agg(['size', 'mean']).sort_values('size', ascending=False)
            by_well[p] = [[w, int(n), round(100 * m, 2)] for w, (n, m) in t.iterrows()]
    agree = None
    if len(flag) == 2:
        (a, fa), (b, fb) = flag.items()
        agree = {'a': a, 'b': b, 'both': int((fa & fb).sum()), 'only_a': int((fa & ~fb).sum()),
                 'only_b': int((~fa & fb).sum()), 'neither': int((~fa & ~fb).sum())}
    agree_plate = {}
    if len(flag) == 2:
        (a, fa), (b, fb) = flag.items()
        for p, idx in obs.groupby(plate, observed=True).groups.items():
            x, y = fa.loc[idx], fb.loc[idx]
            agree_plate[str(p)] = {'both': int((x & y).sum()), 'only_a': int((x & ~y).sum()),
                                   'only_b': int((~x & y).sum()), 'neither': int((~x & ~y).sum())}
    out = {'callers': list(flag), 'by_plate': by_plate, 'by_well': by_well, 'well_caller': first, 'agree': agree,
           'agree_plate': agree_plate}
    if emb is not None and first:
        out['map'] = {**_xy(emb, take), 'call': flag[first].to_numpy()[take].astype(int).tolist(),
                      **{m: np.round(np.log10(obs[m].to_numpy(float)[take] + 1), 3).tolist()
                         for m in ('gene_count', 'tscp_count', 'mread_count') if m in obs}}
    return out


# --- CellBender ------------------------------------------------------------------------------------------------------
def cellbender(knee: pd.DataFrame, curves: dict, metrics: pd.DataFrame, called: pd.DataFrame,
               extra: Optional[pd.DataFrame] = None) -> dict:
    """CellBender per batch: the knee (barcodes ranked by raw UMIs, coloured by cell probability; a display sample),
    the training curves, CellBender's metrics, and what happens to the called nuclei later (kept / removed).
    `knee`: plate, rank, umis, p (blank = not analysed). `called`: per plate, called and kept (after all QC).
    `extra`: more columns per plate for the metrics table (e.g. the median ambient share), indexed by plate."""
    plates = sorted(knee['plate'].astype(str).unique())
    kn = {}
    for p in plates:
        k = knee[knee['plate'].astype(str) == p].sort_values('rank')
        kn[p] = {'rank': k['rank'].astype(int).tolist(), 'umis': k['umis'].astype(int).tolist(),
                 'p': [None if not np.isfinite(v) else round(float(v), 3) for v in k['p']]}
    keep = ['expected_cells', 'found_cells', 'found_empties', 'fraction_counts_removed_from_cells',
            'average_counts_removed_per_cell', 'convergence_indicator']
    m = metrics.reindex(plates)[[c for c in keep if c in metrics]]
    if extra is not None:
        m = m.join(extra.set_axis(extra.index.astype(str)).reindex(plates))
    return {'plates': plates, 'knee': kn, 'curves': {p: curves.get(p) for p in plates},
            'metrics': {'header': ['plate'] + list(m.columns),
                        'rows': [[p] + [_num(v) for v in m.loc[p]] for p in plates]},
            'called': called.reindex(plates).reset_index().to_dict('list')}


# --- Outliers --------------------------------------------------------------------------------------------------------
METRICS = (('mread_count', 'reads', True), ('gene_count', 'genes', True), ('tscp_count', 'transcripts', True),
           ('pct_counts_mito', 'mito %', False), ('pct_rrna', 'rRNA %', False))


def outliers(obs: pd.DataFrame, clusters: str, thresholds: pd.DataFrame, flags: pd.DataFrame,
             group: Optional[str] = None, emb: Optional[np.ndarray] = None, ambient: Optional[dict] = None) -> dict:
    """Strip plots per cluster and metric for the singlets: every removed nucleus and a sample of up to VIOLIN_MAX
    kept ones, coloured by the first rule that removes it (order of `flags` columns); each cluster's limits; the
    median per `group` (e.g. plate) per cluster; and a table per cluster: medians, limits, nuclei removed per rule
    (first rule only, so the counts add up) and kept. `ambient`: {column, max_median, medians, flagged, n}; its column
    is added as a metric to plot (no limits) and to the table."""
    rules = [r for r in flags.columns if r not in ('doublet', 'any')]
    metrics = [(m, label, log) for m, label, log in METRICS if m in rules]
    amb = ambient['column'] if ambient else None
    plotted = metrics + ([(amb, 'ambient share', False)] if amb else [])
    single = ~flags['doublet'].to_numpy()
    o = obs.loc[single]
    f = flags.loc[single, rules].to_numpy()
    first = np.where(f.any(1), f.argmax(1) + 1, 0)           # 0 = kept, k = first failing rule (1-based)
    cats = [str(c) for c in _sorted_categories(obs[clusters]) if str(c) in set(o[clusters].astype(str))]
    lab = o[clusters].astype(str).to_numpy()
    rng = np.random.default_rng(SEED)
    shown = [m for m, _, _ in METRICS if m in rules or m == 'tscp_count'] + ([amb] if amb else [])  # transcripts always
    pts = {'cluster': [], 'reason': [], 'x': [], 'y': [], **{m: [] for m in shown}}
    xy = np.asarray(emb)[single, :2] if emb is not None else None
    for i, c in enumerate(cats):
        pos = np.flatnonzero(lab == c)
        keep, gone = pos[first[pos] == 0], pos[first[pos] > 0]
        take = np.sort(np.concatenate([gone, rng.choice(keep, min(len(keep), VIOLIN_MAX), replace=False)]))
        pts['cluster'] += [i] * len(take)
        pts['reason'] += first[take].tolist()
        for m in shown:
            pts[m] += [None if not np.isfinite(v) else v for v in np.round(o[m].to_numpy(float)[take], 3).tolist()]
        if xy is not None:
            pts['x'] += np.round(xy[take, 0], 3).tolist()
            pts['y'] += np.round(xy[take, 1], 3).tolist()
    th = {m: [[_num(thresholds.at[c, f'{m}_low']) if c in thresholds.index else None,
               _num(thresholds.at[c, f'{m}_high']) if c in thresholds.index else None] for c in cats]
          for m, _, _ in metrics}
    if amb:
        th[amb] = [[None, None] for _ in cats]
    med = None
    if group is not None:
        g = o[group].astype(str)
        groups = sorted(g.unique())
        med = {'groups': groups, 'values': {m: [[_num(o.loc[(lab == c) & (g == p).to_numpy(), m].median())
                                                  if ((lab == c) & (g == p).to_numpy()).any() else None
                                                  for p in groups] for c in cats] for m, _, _ in plotted},
               'n': [[int(((lab == c) & (g == p).to_numpy()).sum()) for p in groups] for c in cats]}
    table = []
    for c in cats:
        s = lab == c
        row = [c, int(s.sum())]
        for m, _, _ in metrics:
            if m in ('mread_count', 'gene_count', 'pct_counts_mito', 'pct_rrna'):
                lo, hi = th[m][cats.index(c)]
                row += [_num(o.loc[s, m].median())] + ([lo] if m in ('mread_count', 'gene_count') else []) + [hi]
        row += [int((first[s] == k + 1).sum()) for k in range(len(rules))] + [int((first[s] == 0).sum())]
        if amb:
            row += [ambient['medians'].get(c), 'flagged' if c in ambient['flagged'] else '']
        table.append(row)
    scatter = ([[m, label, log] for m, label, log in METRICS if m in shown]
               + ([[amb, 'ambient share', False]] if amb else []))
    return {'clusters': cats, 'metrics': [[m, label, log] for m, label, log in plotted], 'points': pts,
            'scatter_metrics': scatter, 'ambient': ambient,
            'thresholds': th, 'medians': med, 'rules': rules, 'table': table, 'sample': VIOLIN_MAX,
            'totals': {'singlets': int(single.sum()), 'kept': int((first == 0).sum()),
                       **{r: int((first == k + 1).sum()) for k, r in enumerate(rules)},
                       **{f'{r}_any': int(f[:, k].sum()) for k, r in enumerate(rules)}}}


def _num(v):
    if v is None:
        return None
    v = float(v)                                   # numpy float32 is not a Python float: convert before the check
    return round(v, 3) if np.isfinite(v) else None


# --- TopOMetry -------------------------------------------------------------------------------------------------------
def topometry(evaluation: Optional[pd.DataFrame], global_id: Optional[dict], local_id: Optional[pd.Series],
              embeddings: Dict[str, np.ndarray], take: np.ndarray, colour: dict, removed: Optional[dict] = None,
              k_ecc: int = 30) -> dict:
    """Geometry preservation per representation (with the mean of the scores, and whether it is a basis or a 2-D map),
    intrinsic dimension (global estimates, local histogram), and the 2-D embeddings side by side. Maps can be coloured
    by cluster, by `removed` (codes + categories + colours for the `take` nuclei) or by local eccentricity: per nucleus,
    sqrt(1 - λmin / λmax) (ellipse eccentricity) of its `k_ecc` nearest neighbours on that map (0 = round
    neighbourhood, 1 = a line)."""
    if evaluation is not None:
        evaluation = evaluation.copy()
        if 'representation' not in evaluation:                       # names kept in the index
            if not pd.api.types.is_string_dtype(evaluation.index) and evaluation.index.dtype != object:
                raise ValueError('TopOMetry scores need representation names (a column or the index)')
            evaluation = evaluation.rename_axis('representation').reset_index()
        scores = [c for c in ('PF1', 'PJS', 'SP') if c in evaluation]
        evaluation['mean'] = evaluation[scores].mean(1)
        evaluation['kind'] = np.where(evaluation['representation'].isin(list(embeddings)), 'map', 'basis')
        evaluation = evaluation.sort_values(['kind', 'mean'], ascending=[True, False])
        evaluation[scores + ['mean']] = evaluation[scores + ['mean']].round(3)
    blank = lambda v: None if isinstance(v, float) and not np.isfinite(v) else v      # noqa: E731 - missing score: blank
    ev = [[blank(v) for v in row] for row in evaluation.values.tolist()] if evaluation is not None else []
    loc = None
    if local_id is not None:
        v = local_id.dropna().to_numpy(float)
        p99 = float(np.quantile(v, 0.99))
        counts, edges = np.histogram(v[v <= p99], bins=40)
        loc = {'counts': counts.tolist(), 'edges': np.round(edges, 2).tolist(), 'median': round(float(np.median(v)), 1),
               'p99': round(p99, 1)}
    ecc = {name: _eccentricity(arr) for name, arr in embeddings.items()}
    local_ecc = {name: _local_eccentricity(arr, take, k_ecc) for name, arr in embeddings.items()}
    return {'evaluation': {'header': list(evaluation.columns) if evaluation is not None else [], 'rows': ev},
            'global_id': {m: _id_range(v) for m, v in (global_id or {}).items()},
            'local_id': loc, 'eccentricity': ecc,
            'maps': [{'name': n, **_xy(a, take), 'ecc': local_ecc[n]} for n, a in embeddings.items()], 'colour': colour,
            'removed': removed, 'k_ecc': k_ecc}


def _local_eccentricity(a: np.ndarray, take: np.ndarray, k: int) -> list:
    """Per nucleus in `take`: eccentricity of its k nearest neighbours on the 2-D map (all nuclei are neighbours)."""
    from scipy.spatial import cKDTree
    a = np.asarray(a, float)[:, :2]
    k = min(k, len(a))                                              # small maps: every nucleus is a neighbour
    if k < 3:                                                       # too few points for a neighbourhood shape
        return [None] * len(take)
    _, nn = cKDTree(a).query(a[take], k=k)
    p = a[nn] - a[nn].mean(1, keepdims=True)
    cov = np.einsum('nki,nkj->nij', p, p) / k
    ev = np.linalg.eigvalsh(cov)                                    # ascending
    e = np.sqrt(np.clip(1 - ev[:, 0] / np.maximum(ev[:, 1], 1e-12), 0, 1))
    return np.round(e, 3).tolist()


def _id_range(v) -> str:
    """A global dimension estimate: one value, or min–max over the neighbourhood sizes (k) TopOMetry tried."""
    if not isinstance(v, dict):
        return f'{float(np.asarray(v).ravel()[0]):.0f}'
    vals = {int(k): float(np.asarray(x).ravel()[0]) for k, x in v.items()}
    if not vals:                                                    # no estimate (e.g. too few nuclei)
        return '–'
    lo, hi = min(vals.values()), max(vals.values())
    return f'{lo:.0f}–{hi:.0f} (k {min(vals)}–{max(vals)})'


def _eccentricity(a: np.ndarray) -> float:
    """How elongated the whole embedding is: sqrt(1 - λmin / λmax) of its 2-D covariance, i.e. the eccentricity of the
    ellipse whose axes are sqrt(λ) (0 = round, near 1 = a line)."""
    a = np.asarray(a, float)[:, :2]
    ev = np.sort(np.linalg.eigvalsh(np.cov(a[np.isfinite(a).all(1)].T)))
    return round(float(np.sqrt(1 - ev[0] / ev[1])) if ev[1] > 0 else 0.0, 3)


# --- Clusters --------------------------------------------------------------------------------------------------------
def clusters(obs: pd.DataFrame, resolutions: Sequence[str], emb: np.ndarray, take: np.ndarray,
             colour_cols: Dict[str, dict]) -> dict:
    """Clusters on the embedding (and plate, sublibrary...), plus two views across resolutions: flows between
    neighbouring resolutions (Sankey) and the Jaccard index between their clusters (stability)."""
    labs = {r: obs[r].astype(str) for r in resolutions}
    cats = {r: [str(c) for c in _sorted_categories(obs[r])] for r in resolutions}
    flows, jaccard = [], []
    for a, b in zip(resolutions, resolutions[1:], strict=False):
        ct = pd.crosstab(labs[a], labs[b]).reindex(index=cats[a], columns=cats[b], fill_value=0)
        flows.append([[i, j, int(ct.iat[i, j])] for i in range(ct.shape[0]) for j in range(ct.shape[1])
                      if ct.iat[i, j] > 0])
        size_a, size_b = ct.sum(1).to_numpy()[:, None], ct.sum(0).to_numpy()[None, :]
        jac = ct.to_numpy() / (size_a + size_b - ct.to_numpy())
        jaccard.append(np.round(jac, 3).tolist())
    best = [[round(float(max(row)), 3) for row in j] for j in jaccard]     # each cluster's best match at the next step
    tree = _clustree(labs, cats, resolutions)
    return {'resolutions': list(resolutions), 'categories': cats, 'sizes': {r: labs[r].value_counts().reindex(
            cats[r]).astype(int).tolist() for r in resolutions}, 'flows': flows, 'jaccard': jaccard, 'best': best,
            'map': _xy(emb, take), 'colour_by': colour_cols, 'tree': tree}


def _clustree(labs: Dict[str, pd.Series], cats: Dict[str, list], resolutions: Sequence[str],
              min_prop: float = 0.1) -> dict:
    """A clustree-style tree (Zappia & Oshlack 2018): one row per resolution, one node per cluster (size = nuclei),
    an edge from a cluster to a cluster at the next resolution when that one takes at least `min_prop` of its nuclei
    from it ('in-proportion'). Node stability = mean, over the other resolutions, of the best Jaccard index with any of
    their clusters. x positions: each row ordered by the weighted mean position of its parents, then spread evenly."""
    R = list(resolutions)
    ct = {(a, b): pd.crosstab(labs[a], labs[b]).reindex(index=cats[a], columns=cats[b], fill_value=0).to_numpy()
          for a in R for b in R if a != b}
    size = {r: labs[r].value_counts().reindex(cats[r]).to_numpy() for r in R}

    def jac(a, b):
        c = ct[(a, b)]
        return c / (size[a][:, None] + size[b][None, :] - c)
    stab = {r: (np.mean([jac(r, q).max(1) for q in R if q != r], axis=0) if len(R) > 1
                else np.full(len(cats[r]), np.nan)) for r in R}   # one resolution: no stability
    order = np.argsort(-size[R[0]])
    x = {R[0]: np.empty(len(order))}
    x[R[0]][order] = np.linspace(0, 1, len(order)) if len(order) > 1 else [0.5]
    for _ in range(3):                      # a few down and up sweeps settle the order
        for a, b in zip(R, R[1:], strict=False):
            c = ct[(a, b)]
            raw = (c * x[a][:, None]).sum(0) / np.maximum(c.sum(0), 1)
            x[b] = np.empty(len(raw))
            x[b][np.argsort(raw)] = np.linspace(0, 1, len(raw))
        for a, b in zip(R[::-1], R[::-1][1:], strict=False):
            c = ct[(a, b)]
            raw = (c * x[a][:, None]).sum(0) / np.maximum(c.sum(0), 1)
            x[b] = np.empty(len(raw))
            x[b][np.argsort(raw)] = np.linspace(0, 1, len(raw))
    nodes, edges = [], []
    for i, r in enumerate(R):
        for j, c in enumerate(cats[r]):
            nodes.append([i, round(float(x[r][j]), 4), c, int(size[r][j]), _num(stab[r][j])])
    for i, (a, b) in enumerate(zip(R, R[1:], strict=False)):
        c = ct[(a, b)]
        inprop = c / np.maximum(size[b][None, :], 1)
        for p, q in zip(*np.nonzero(inprop >= min_prop), strict=True):
            edges.append([i, round(float(x[a][p]), 4), round(float(x[b][q]), 4), int(c[p, q]),
                          round(float(inprop[p, q]), 3), cats[a][p], cats[b][q]])
    return {'nodes': nodes, 'edges': edges, 'min_prop': min_prop}
