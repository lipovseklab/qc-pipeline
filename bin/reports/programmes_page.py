"""The programmes report: one self-contained HTML page per scope of the programmes stage.

Tabs: Overview, Projection, Explore obs, Programmes (Choosing k, Overview, GEP explorer, Within a cluster, Usage,
Heatmaps), Methods, Provenance, References. The page shares templates/report.js and the panels in _shared.html.j2
with the clusters report.

Inputs: the scope's AnnData from the stage (bin/programmes.py finish: usage in obs, uns['programmes…']) and the
scope's tables folder (geps, gene_scores, programme_genes, enrichment, k_rule_steps; CSV.gz). Usage summaries
(heatmaps, deciles, knee curves) use every nucleus; maps use a sample.
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional

import anndata as ad
import numpy as np
import pandas as pd

from . import summaries as su
from .clusters_page import cluster_names, key, maps_fact, plain, projection_columns
from programme_rules.membership import MIN_GROUPS
from .references import cite, plotting
from .report import (DARKPUR, DEEPPUR, MISSING, RAMPS, _cells, _hex, _matrix, _numbers, classify_obs, clean_label,
                     input_file, render_page, subsample)

PANEL_PROGRAMME = 3      # programme genes per GEP on the explorer maps (highest within-cluster rho)
PANEL_MARKERS = 2        # marker genes per GEP on the explorer maps (best cNMF score rank)
PANEL_MAPS = PANEL_PROGRAMME + PANEL_MARKERS   # gene maps in all: free programme slots take more markers
TABLE_GENES = 50         # genes listed for a GEP with no marker gene (its top genes by score)
ENRICH_SETS = 40         # gene sets per GEP, source and database (significant, by |score|)
TOP_TERMS = 3            # GO terms per GEP in the overview table
DATABASES = (('progeny', 'PROGENy pathways'), ('gobp', 'GO biological process'),
             ('collectri', 'CollecTRI transcription factors'))
RELIABILITY = ('reproducibility', 'cosine to cNMF consensus', 'cosine at previous k', 'cosine at next k')
NO_ORDER = 'all nuclei'  # the one value of the order column when no order column is set
QS = np.arange(10, 100, 10)
LOG2_PSEUDO = 0.01       # heatmap log2 scale: added to both means, so a mean of 0 stays finite
LOG2_CLIP = 3            # heatmap log2 scale: colours end at ±3 (8-fold); hover gives the value


def _read(folder: Path, name: str) -> pd.DataFrame:
    """A stage table without its subset column; cluster labels as text."""
    table = pd.read_csv(folder / f'{name}.csv.gz', dtype={'cluster': str}, keep_default_na=False,
                        na_values=[''])
    return table.drop(columns='subset', errors='ignore')


def _view(adata, names, clusters, order, replicate, group, sample='') -> ad.AnnData:
    """An obs-only AnnData with usage as GEP_<n>, the cluster as 'cluster', the order as 'order' (a constant
    column when no order is set), and the replicate, group and sample, when set, as 'replicate', 'group' and
    'sample', for the summaries in reports.summaries. Fixed names, so a source column called e.g. 'order' cannot
    take the place of another."""
    obs = pd.DataFrame({f'GEP_{i}': adata.obs[n].to_numpy(dtype=float) for i, n in enumerate(names, start=1)},
                       index=adata.obs_names)
    obs['cluster'] = adata.obs[clusters].to_numpy()
    obs['order'] = adata.obs[order].to_numpy() if order else NO_ORDER
    for name, col in (('replicate', replicate), ('group', group), ('sample', sample)):
        if col:
            obs[name] = adata.obs[col].to_numpy()
    for col in obs.columns[[dt == np.dtype(object) or pd.api.types.is_string_dtype(dt) for dt in obs.dtypes]]:
        obs[col] = pd.Categorical(obs[col])
    for name, col in (('order', order), ('cluster', clusters), ('sample', sample)):    # keep the category order
        if col and hasattr(adata.obs[col], 'cat'):
            cats = [str(c) for c in adata.obs[col].cat.categories]
            obs[name] = pd.Categorical(obs[name].astype(str), categories=cats)
    return ad.AnnData(obs=obs)


# --- GEPs -------------------------------------------------------------------------------------------------------
def _detected(adata, genes) -> dict:
    """% of nuclei with the gene detected."""
    genes = [g for g in dict.fromkeys(genes) if g in adata.var_names]
    X = adata[:, genes].X
    share = np.asarray((X > 0).sum(axis=0)).ravel() / max(adata.n_obs, 1) * 100
    return dict(zip(genes, share.round(1), strict=True))


def programme_map_genes(programme: pd.DataFrame, genes, n: int = PANEL_PROGRAMME) -> dict:
    """GEP -> its n programme genes with the highest within-cluster rho (any active cluster), among `genes`."""
    p = programme[programme['programme'] & programme['gene'].isin(set(genes))]
    best = p.groupby(['gep', 'gene'])['rho'].max().reset_index().sort_values(['gep', 'rho'], ascending=[True, False])
    return {int(g): list(d['gene'].head(n)) for g, d in best.groupby('gep')}


def _geps(adata, view, rec, gene_scores, programme, min_cells) -> dict:
    """Per GEP: the genes of the score table (marker genes, or the top genes by score if none), the map genes
    ([gene, 'programme' | 'marker', % detected]: programme genes first) and the mean usage."""
    use = su.gep_use(view, 'cluster', min_cells)
    shown = {}
    for g, d in gene_scores.groupby('gep'):
        d = d.sort_values('rank')
        shown[int(g)] = d[d['marker']] if d['marker'].any() else d.head(TABLE_GENES)
    by_rho = programme_map_genes(programme, adata.var_names)
    detected = _detected(adata, [x for d in shown.values() for x in d['gene']] +
                         [x for v in by_rho.values() for x in v])
    out = {}
    for i, name in enumerate(rec['gep_names'], start=1):
        lists = rec['gene_lists'][name]
        d = shown.get(i, gene_scores.iloc[:0])
        kind = 'marker' if lists.get('marker') else 'top-score'          # no marker gene: the top genes by score
        prog = by_rho.get(i, [])
        markers = [x for x in (list(lists.get('marker') or []) or list(lists.get('top') or []))
                   if x in adata.var_names and x not in prog]
        panel = [[x, 'programme'] for x in prog] + [[x, kind] for x in markers[:PANEL_MAPS - len(prog)]]
        out[str(i)] = {
            'genes': [[r.gene, int(r.rank), *_numbers([r.score, r.r2, r.spearman]), detected.get(r.gene)]
                      for r in d.itertuples(index=False)],
            'panel': [[x, kind, detected.get(x)] for x, kind in panel],
            'kept': int(d['marker'].sum()), 'fallback': not bool(d['marker'].any()),
            'mean': _numbers([use.loc[i, 'mean_usage']])[0]}
    return out


def _terms(enrichment, gep, pval) -> dict:
    """Significant gene sets of one GEP per database: by score, and within each active cluster."""
    sets = enrichment[(enrichment['gep'] == gep) & (enrichment['padj'] < pval)]
    out = {}
    for db, d in sets.groupby('database'):
        strongest = lambda t: t.loc[t['score'].abs().sort_values(ascending=False).index[:ENRICH_SETS]]  # noqa: E731
        rows = lambda t: [[clean_label(s), *_numbers([sc, q])]                                          # noqa: E731
                          for s, sc, q in zip(t['geneset'], t['score'], t['padj'], strict=True)]
        score = d[d['method'] == 'score']
        within = d[d['method'] == 'within cluster']
        out[db] = {'score': rows(strongest(score)),
                   'within': {str(c): rows(strongest(t)) for c, t in within.groupby('cluster')}}
    return out


def _top_go(terms, used) -> tuple:
    """The strongest positive GO sets by score, and within the active clusters."""
    go = terms.get('gobp', {})
    by_score = [x[0] for x in go.get('score', []) if x[1] and x[1] > 0][:TOP_TERMS]
    within = sorted((x for c in used for x in go.get('within', {}).get(c, []) if x[1] and x[1] > 0),
                    key=lambda x: -x[1])
    return by_score, list(dict.fromkeys(x[0] for x in within))[:TOP_TERMS]


ANTI_RHO = 0.3        # default of --anti-rho: GEPs are anti-correlated in a cluster when Spearman rho < -anti_rho


def anti_correlated(view, geps, min_cells: int, anti_rho: float = ANTI_RHO) -> dict:
    """Per cluster (at least `min_cells` nuclei with usage for every GEP) and GEP: the GEPs whose usage is
    anti-correlated with it across those nuclei (Spearman rho < -anti_rho), most negative first, as [[gep, rho]].
    Usages share each nucleus (they sum to 1), so two GEPs that split a cluster between them are anti-correlated.
    GEPs with no usage spread in the cluster have no rho. A cluster that is not tested (too few nuclei, or fewer
    than 2 GEPs that vary) has no entry; a tested one with no pair has an empty one."""
    from scipy.stats import spearmanr
    lab = view.obs['cluster'].astype(str).to_numpy()
    X = view.obs[[f'GEP_{g}' for g in geps]].to_numpy(dtype=float)
    out = {}
    for c in [str(c) for c in su._sorted_categories(view.obs['cluster'])]:
        x = X[lab == c]
        x = x[~np.isnan(x).any(axis=1)]                 # nuclei without usage (no HVG counts) would make rho NaN
        if len(x) < min_cells:
            continue
        varies = np.nanstd(x, axis=0) > 0
        if varies.sum() < 2:
            continue
        rho = np.full((len(geps), len(geps)), np.nan)
        sub = spearmanr(x[:, varies]).statistic
        rho[np.ix_(varies, varies)] = sub if np.ndim(sub) == 2 else np.array([[1, sub], [sub, 1]])
        per = {}
        for a, g in enumerate(geps):
            hits = sorted((rho[a, b], h) for b, h in enumerate(geps) if b != a and rho[a, b] < -anti_rho)
            if hits:
                per[str(g)] = [[int(h), round(float(r), 2)] for r, h in hits]
        out[clean_label(c)] = per                       # every tested cluster, so the page can tell untested ones
    return out


def programme_payload(view, geps, programme, enrichment, rule, palette=None, anti_rho: float = ANTI_RHO) -> dict:
    """Per GEP: reliability, η², active clusters and the knee curve, programme genes (within-cluster ρ), enrichment,
    and the usage deciles per cluster × order group."""
    cut, pval, min_cells = rule['programme_rho'], rule['pval'], rule['min_cells']
    lab = view.obs['cluster'].astype(str)
    sizes = lab.value_counts()
    rows, curves, genes, terms = {}, {}, {}, {}
    for row in geps.to_dict('records'):
        g = int(row['gep'])
        used = [u for u in str(row['active clusters']).split(';') if u and u != 'nan']
        means = view.obs[f'GEP_{g}'].groupby(lab).mean()
        means = means[[c for c in means.index if sizes[c] >= min_cells]].sort_values(ascending=False)
        curves[str(g)] = {'clusters': [str(c) for c in means.index], 'means': _numbers(means.to_numpy()),
                          'using': used}
        p = programme[programme['gep'] == g]
        terms[str(g)] = _terms(enrichment, g, pval)
        top_score, top_within = _top_go(terms[str(g)], used)
        rows[str(g)] = {
            'gep': g, 'using': used, 'eta2': _numbers([row['eta2']])[0], 'markers': int(row['marker genes']),
            'reliability': {k: _numbers([row[k]])[0] for k in RELIABILITY if k in row},
            'programme': int(p.loc[p['programme'], 'gene'].nunique()),
            'against': int(p.loc[p['against'], 'gene'].nunique()),
            'top_score': top_score, 'top_within': top_within}
        if len(p):
            wide = p.pivot_table(index=['gene', 'rank'], columns='cluster', values='rho').reset_index()
            wide = wide.sort_values('rank')
            cl = [c for c in used if c in wide.columns]
            genes[str(g)] = {'clusters': cl, 'rows': [[x['gene'], int(x['rank']), *_numbers([x[c] for c in cl])]
                                                      for _, x in wide.iterrows()]}
    return {'cut': cut, 'rows': rows, 'curves': curves, 'genes': genes, 'terms': terms,
            'usage': usage_deciles(view, [int(g) for g in geps['gep']], rule.get('replicate'), min_cells, palette),
            'anti': anti_correlated(view, [int(g) for g in geps['gep']], min_cells, anti_rho), 'anti_rho': anti_rho}


def usage_deciles(view, geps, replicate, min_cells, palette=None) -> dict:
    """Per GEP, cluster and order value: the deciles of usage over every nucleus (10th to 90th percentile), the
    number of nuclei, and the mean usage of each replicate. Groups under `min_cells` nuclei are left out. With a sample
    column in the view: the same per sample ('samples'), in sample_order. `palette`:
    order value -> colour."""
    obs = view.obs
    lab, order = obs['cluster'].astype(str).to_numpy(), obs['order'].astype(str).to_numpy()
    rep = obs['replicate'].astype(str).to_numpy() if replicate else None      # `replicate`: the source column's name
    clusters = [str(c) for c in su._sorted_categories(obs['cluster'])]
    values = [str(c) for c in su._sorted_categories(obs['order'])]
    groups = [(c, a, idx) for c in clusters for a in values
              if len(idx := np.flatnonzero((lab == c) & (order == a))) >= min_cells]
    data = {}
    for g in geps:
        v = obs[f'GEP_{g}'].to_numpy(dtype=float)
        out = []
        for _c, _a, idx in groups:
            x = v[idx]
            reps = []
            if rep is not None:
                s = pd.Series(x).groupby(rep[idx]).agg(['mean', 'size'])
                reps = [[clean_label(k), *_numbers([m]), int(n)] for k, (m, n) in s.iterrows() if n >= min_cells]
            out.append([*_numbers(np.percentile(x, QS)), int(len(x)), reps])
        data[str(g)] = out
    out = {'groups': [[c, a] for c, a, _ in groups], 'ages': values, 'clusters': clusters, 'data': data,
           'replicate': replicate or '', 'colours': {a: _hex(palette[a]) for a in values if a in (palette or {})}}
    if 'sample' in obs:
        out['samples'] = sample_deciles(obs, geps, min_cells)
    return out


def sample_order(obs) -> dict:
    """Sample -> its order value (the most common one), samples in samplesheet order: the order of the sample
    column's categories (natural order if it has none). With an order column, samples sort by order value first."""
    sample, order = obs['sample'].astype(str).to_numpy(), obs['order'].astype(str).to_numpy()
    of = pd.Series(order).groupby(sample).agg(lambda s: s.value_counts().index[0])
    rank = {str(a): i for i, a in enumerate(su._sorted_categories(obs['order']))}
    col = obs['sample']                                 # categories as stored; no natural re-sort of numbers or ages
    sheet = {str(s): i for i, s in enumerate(col.cat.categories if hasattr(col, 'cat') else su._sorted_categories(col))}
    names = sorted(of.index, key=lambda s: (rank.get(of[s], len(rank)), sheet.get(s, len(sheet))))
    return {s: of[s] for s in names}


def sample_deciles(obs, geps, min_cells) -> dict:
    """Per GEP and sample: the usage deciles and the number of nuclei (usage_deciles). Samples as sample_order gives
    them; each with its order value."""
    of = sample_order(obs)
    rows = pd.Series(np.arange(len(obs))).groupby(obs['sample'].astype(str).to_numpy()).indices   # one pass
    names = [s for s in of if len(rows.get(s, ())) >= min_cells]
    idx = {s: rows[s] for s in names}
    data = {str(g): [[*_numbers(np.percentile(v[idx[s]], QS)), int(len(idx[s]))] for s in names]
            for g in geps for v in [obs[f'GEP_{g}'].to_numpy(dtype=float)]}
    return {'names': [clean_label(s) for s in names], 'order': [of[s] for s in names], 'data': data}


def heatmap_log2(view) -> dict:
    """The heatmaps' log2 scale: each GEP's mean usage over every nucleus of the view (by GEP number), the
    pseudo-count and the clip. A cell is log2((group mean + pseudo) / (overall mean + pseudo))."""
    overall = view.obs[su.gep_columns(view)].mean()
    return {'overall': {str(su.gep_number(c)): v for c, v in zip(overall.index, _numbers(overall, 6), strict=True)},
            'pseudo': LOG2_PSEUDO, 'clip': LOG2_CLIP}


def heatmaps(view, group, palette, min_cells: int) -> dict:
    """Mean usage by cluster, by order value, by cluster × order value and, with a sample column, by cluster × sample
    (rows, row blocks, row colours, z). Groups under `min_cells` nuclei (programmes_min_cells_group) are left out."""
    blocks = su.cluster_blocks(view, 'cluster', group)
    by_cluster, tree = su.usage_by_cluster(view, 'cluster', group, min_cells, tree=True)
    geps = list(by_cluster.columns)
    colour = lambda a: _hex(palette[a]) if a in palette else None          # noqa: E731
    label = lambda c: clean_label(f'{blocks[c]} · {c}' if group else c)       # noqa: E731
    ordered = view.obs['order'].nunique() > 1
    out = {'by_cluster': {'rows': [clean_label(r) for r in by_cluster.index],
                          'blocks': [clean_label(blocks[r]) for r in by_cluster.index], 'colours': None,
                          'geps': [int(g) for g in geps], 'z': _matrix(by_cluster),
                          'tree': [[[round(v, 2) for v in x], _numbers(h, 4)] for x, h in tree]}}
    if 'sample' in view.obs:
        of = sample_order(view.obs)
        grid = su.usage_by_cluster_and_order(view, 'cluster', 'sample', geps, group, min_cells, values=list(of))
        out['cluster_sample'] = {'rows': [clean_label(s) for _, s in grid.index],
                                 'blocks': [label(c) for c, _ in grid.index],
                                 'colours': [colour(of[s]) for _, s in grid.index] if ordered else None,
                                 'geps': [int(g) for g in geps], 'z': _matrix(grid)}
    if not ordered:
        return out
    by_order = su.usage_by_order(view, 'order', geps, group, min_cells)
    split = [str(i).split(' | ', 1) if group else ['', str(i)] for i in by_order.index]
    out['by_order'] = {'rows': [clean_label(a) for _, a in split], 'blocks': [clean_label(b) for b, _ in split],
                       'colours': [colour(a) for _, a in split], 'geps': [int(g) for g in geps],
                       'z': _matrix(by_order)}
    grid = su.usage_by_cluster_and_order(view, 'cluster', 'order', geps, group, min_cells)
    out['cluster_order'] = {'rows': [clean_label(a) for _, a in grid.index],
                            'blocks': [label(c) for c, _ in grid.index],
                            'colours': [colour(a) for _, a in grid.index], 'geps': [int(g) for g in geps],
                            'z': _matrix(grid)}
    return out


# --- choosing k -------------------------------------------------------------------------------------------------
def k_rule(rec, steps) -> dict:
    """The k rule over the grid: per k the new reliable GEPs for each r, the density threshold and its histogram."""
    kr = rec.get('k_rule', {})
    hist = kr.get('histograms', {})
    new_cols = [c for c in steps.columns if c.startswith('new reliable')]
    cut = dict(zip(steps['k'].astype(int).astype(str), steps['threshold'], strict=True))
    return {
        'k': [int(k) for k in steps['k']], 'chosen': rec['chosen'], 'picks': rec.get('picks', {}),
        'threshold': rec['threshold'], 'threshold_method': rec['threshold_method'], 'rule': kr.get('rule', {}),
        'new': {c.removeprefix('new reliable ').strip('()'): _numbers(steps[c]) for c in new_cols},
        'steps': {'header': list(steps.columns),
                  'rows': [[None if pd.isna(v) else (v.item() if hasattr(v, 'item') else v) for v in r]
                           for r in steps.itertuples(index=False)]},
        'histograms': {str(k): {'edges': _numbers(h.get('edges', []), 4),
                                'counts': [int(c) for c in h.get('counts', [])], 'threshold': cut.get(str(k))}
                       for k, h in hist.items()},
    }


# --- overview ---------------------------------------------------------------------------------------------------
def overview(adata, rec, view, clusters, replicate, take, gep_rows) -> dict:
    """Key numbers, warnings and tables of the Overview tab."""
    chosen = rec['chosen']
    grid = rec.get('grid', {})
    facts = [['Nuclei', f'{adata.n_obs:,}'], *maps_fact(adata.n_obs, take), ['GEPs (k)', f'{rec["k"]}'],
             ['Density threshold', f'{rec["threshold"]}'], ['cNMF genes', f'{rec["genes"]["cnmf genes"]:,}'],
             [f'Clusters ({clusters})', f'{view.obs["cluster"].nunique()}']]
    how = {'title': 'How k was chosen', 'header': ['item', 'value'],
           'rows': [['k grid', ', '.join(str(k) for k in np.atleast_1d(grid.get('k', [])))],
                    ['grid from', grid.get('grid', '')], ['chosen k', f'{rec["k"]} ({chosen.get("how", "")})'],
                    ['density threshold', f'{rec["threshold"]} ({rec["threshold_method"]})'],
                    ['cNMF genes from', rec['genes']['from']]]}
    warnings = []
    if chosen.get('extend'):
        warnings.append('The k rule did not stop in the grid: every step added a reliable GEP. The last usable k is '
                        'used. Extend the grid (more k steps) and run the stage again.')
    if not replicate:
        warnings.append('No replicate column: the usage plots show no replicate means.')
    none = [g for g, r in gep_rows.items() if not r['markers']]
    groups, needed = rec['rule'].get('groups'), rec['rule'].get('min_groups', MIN_GROUPS)
    if groups is not None and groups < needed:
        warnings.append(f'Only {groups} cluster{" × order" if view.obs["order"].nunique() > 1 else ""} groups have at '
                        f'least {rec["rule"]["min_cells"]} nuclei. The marker rule needs {needed}, so no GEP has '
                        'marker genes: the GEP explorer lists their top genes by score.')
    elif none:
        warnings.append(f'GEP {", ".join(none)}: no gene passes the marker rule; the GEP explorer lists their top '
                        'genes by score.')
    unused = [g for g, r in gep_rows.items() if not r['using']]
    if unused:
        warnings.append(f'GEP {", ".join(unused)}: no cluster of at least the minimum size uses it.')
    lab = view.obs['cluster'].astype(str)
    sizes = lab.value_counts()
    uses = {c: [g for g, r in gep_rows.items() if c in r['using']] for c in sizes.index}
    rows = [[c, int(sizes[c]), len(uses[c]), ', '.join(uses[c])]
            for c in [str(x) for x in su._sorted_categories(view.obs['cluster'])]]
    tables = [how, {'title': 'GEPs used by each cluster', 'header': [clusters, 'nuclei', 'GEPs', 'which'],
                    'rows': rows}]
    return {'facts': facts, 'tables': tables, 'warnings': warnings}


# --- the page ---------------------------------------------------------------------------------------------------
def build_payload(adata, tables, *, scope: str = '', replicate: str = '', group: str = '', sample: str = '',
                  max_cells: int = 30000, anti_rho: float = ANTI_RHO) -> dict:
    """Everything the programmes report shows, as JSON-ready values."""
    tables = Path(tables)
    rec = plain(dict(adata.uns[key('programmes', scope)]))
    replicate = replicate if replicate in adata.obs else ''      # optional in the contract (a warning only)
    cols, rule = rec['columns'], {**rec['rule'], 'replicate': replicate}
    clusters, order = cols['clusters'], cols.get('order') or ''
    group = group if group and group in adata.obs else None
    names = list(rec['gep_names'])
    sample = sample if sample and sample in adata.obs else ''
    view = _view(adata, names, clusters, order, replicate, group, sample)
    # the order colours from the AnnData (stored ones kept), so the maps and the heatmap rows agree. On a copy:
    # group_palettes rewrites the column it colours as text categories
    palettes = {}
    if order:
        colours = {k: adata.uns[k] for k in (f'{order}_colors',) if k in adata.uns}
        palettes[order] = su.group_palettes(ad.AnnData(obs=adata.obs[[order]].copy(), uns=colours), order, '')[order]
    palette = palettes.get(order, {})
    geps = _read(tables, 'geps')
    take = subsample(adata.obs[clusters], max_cells)
    columns, excluded = classify_obs(adata.obs, (replicate, order, sample))
    if order in columns:          # a condition, drawn in its colours as in the heatmap rows (even if stored as numbers)
        columns[order] = (columns[order][0], 'cat')
    clusters_rec = plain(dict(adata.uns.get(key('clusters', scope), {})))
    projection = clusters_rec.get('columns', {}).get('projection', key('X_projection', scope))
    programme = _read(tables, 'programme_genes')
    gep_info = _geps(adata, view, rec, _read(tables, 'gene_scores'), programme, rule['min_cells'])
    panel = [g[0] for i in gep_info.values() for g in i['panel']]
    programmes = programme_payload(view, geps, programme, _read(tables, 'enrichment'), rule, palette, anti_rho)
    return {
        'ramps': RAMPS, 'missing': MISSING, 'accent': {'light': DARKPUR, 'dark': '#ba82ff'}, 'deep': DEEPPUR,
        'min_cells': rule['min_cells'], 'rule': rule, 'all': [int(g) for g in geps['gep']],
        'gep_prefix': key('GEP', scope), 'order': order, 'replicate': replicate,
        'projection_columns': projection_columns(columns, clusters, order, replicate, sample),
        'cluster_column': clusters,
        'cells': _cells(adata, adata, list(dict.fromkeys(panel)), projection, columns, palettes, take),
        'geps': gep_info,
        'databases': [[n, t] for n, t in DATABASES if n in rule.get('databases', [])],
        'heatmaps': heatmaps(view, 'group' if group else None, palette, rule['min_cells']),
        'heatmap_log2': heatmap_log2(view),
        'programmes': programmes,
        'k_rule': k_rule(rec, _read(tables, 'k_rule_steps')),
        'cluster_checks': None,
        'cluster_names': cluster_names(adata.obs, clusters, clusters_rec.get('names')),    # clusters_describe
        'cluster_clean': {str(c): clean_label(c) for c in adata.obs[clusters].astype(str).unique()},
        'overview': overview(adata, rec, view, clusters, replicate, take, programmes['rows']),
        'excluded': [[c, why] for c, why in excluded],
        'topometry': None,
        'subsampled': bool(len(take) < adata.n_obs),
        'record': key('programmes', scope),
    }


def references(payload: dict, versions: dict) -> list:
    tools = {'cNMF': (versions.get('cnmf'), 'used'), 'scikit-learn': (versions.get('scikit-learn'), 'used'),
             'Scanpy': (versions.get('scanpy'), 'used'), 'anndata': (versions.get('anndata'), 'used'),
             'decoupler': (versions.get('decoupler'), 'used'), 'Kneedle': (None, 'emulated'),
             'GEP membership rule': (None, 'emulated'),
             'seaborn boxenplot': (None, 'emulated'),       # the usage plots' boxen
             'SuperPlots': (None, 'emulated'),              # usage by cluster x condition: boxen + replicate means
             **plotting()}
    names = {n for n, _ in payload.get('databases', [])}
    for db, refs in (('progeny', ['PROGENy']), ('collectri', ['CollecTRI']),
                     ('gobp', ['Gene Ontology', 'Bader lab gene sets'])):
        if db in names:
            tools.update({ref: (None, 'data') for ref in refs})
    return cite(tools)


def render(payload: dict, title: str, run: dict, versions: dict) -> str:
    return render_page('report.html.j2', 'report.js', payload, title, run, references(payload, versions))


def run_record(adata, rec: dict, payload: dict, *, adata_path: str, tables: str, command: str,
               pipeline_version: str, date: str, extra_versions: Optional[dict] = None,
               pipeline_command: str = '') -> dict:
    """The Provenance tab: command, settings, versions and inputs."""
    return {'command': command, 'pipeline_command': pipeline_command,
            'settings': {**dict(rec.get('settings', {})), 'report.nuclei on maps': len(payload['cells']['x'])},
            'versions': {'pipeline': pipeline_version, **{k: str(v) for k, v in rec.get('versions', {}).items()},
                         **(extra_versions or {})},
            'inputs': {'AnnData': input_file(adata_path, nuclei=adata.n_obs, genes=adata.n_vars),
                       'tables': input_file(tables)},
            'date': date}
