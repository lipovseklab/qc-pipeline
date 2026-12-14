"""Report data from the clusters stage (count-split clusters, their DGEs and GO) and from GEP checks (reliability,
eta², using clusters, within-cluster gene correlations and enrichment).

Both are optional folders of tables (see docs/clusters.md and docs/cnmf-reference.md, "GEP checks"):

clusters tables  ari.csv, lineage.csv, clusters_summary.csv, splits_summary.csv, pair_summary.csv.gz,
                 dge_pairs.csv.gz, dge_markers.csv.gz, camera_go.csv.gz, cluster_logcpm.csv.gz
gep_checks/      reliability.csv, eta2.csv, using.csv, within.csv.gz, ulm_within.csv.gz, meta.json

Every file is optional: the report shows what is there. Values are trimmed for the report (top genes and gene sets per
contrast); the folders keep the full tables.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np
import pandas as pd

from .figures import _sorted_categories

DE_PER_SIDE = 60          # genes per direction and contrast kept in the report (glmTreat FDR < 0.05, by |logFC|)
CAMERA_PER_SIDE = 40      # GO sets per direction and contrast (FDR < 0.05)
UNIQUE_GENES = 4          # unique markers per cluster in the marker dot plot
CLOSEST = 3               # closest clusters: fewest genes beyond 2-fold
CLOSEST_GENES = 6         # genes per direction in a closest-cluster dot plot
WITHIN_SETS = 40          # within-cluster gene sets per GEP, cluster and database (padj < pval, by |score|)
PROGRAMME_RHO = 0.2       # default programme cut-off if meta.json does not give one

# the test labels bin/clusters_edger.R writes in the `test` column (it defines the same strings); the report reads
# them from the payload, so the page has no copy of its own
TESTS = {'paired': 'paired', 'across': 'across replicates', 'nucleus': 'nucleus-level'}
REST = 'vs rest'          # the camera contrast of a cluster against the rest (clusters_edger.R)
# the report's start-resolution table: (splits_summary.csv column, sum or median over the splits, label, hover note).
# A column that is empty for every split (the two across-replicates columns without a replicate column) is left out.
# The two across-replicates columns are written by clusters.py combine (reported only; rule 1 does not use them):
UNPAIRED_ZERO = 'across-replicates pairs sharing a replicate, 0 genes (would merge if tested)'
NO_SHARED = 'across-replicates pairs sharing no replicate (cannot be tested)'
RESOLUTION_COLUMNS = [
    ('clusters', 'median', 'clusters (median of splits)', ''),
    ('pairs tested', 'sum', 'pairs tested', ''),
    ('pairs merged', 'sum', 'pairs merged', ''),
    ('pairs not tested', 'sum', 'pairs not tested', 'fewer shared replicates than the minimum, or too few nuclei'),
    (UNPAIRED_ZERO, 'sum', 'shared replicate: 0 genes',
     'pairs not tested by rule 1 (1 or more shared replicates, but fewer than the minimum) with 0 genes beyond the '
     'fold change. They would merge at a lower minimum. Reported only: rule 1 does not merge them'),
    (NO_SHARED, 'sum', 'no shared replicate',
     'pairs whose clusters share no replicate (with enough nuclei): no test can tell cluster from replicate'),
]
TEXT_SETTINGS = ('min replicates', 'min nuclei', 'max nuclei')   # stage settings the report text quotes


def _num(values, digits=3):
    return [None if v is None or not np.isfinite(v) else float(f'{v:.{digits}g}') for v in np.asarray(values, dtype=float)]


def _read(folder: Optional[Path], name: str, **kw) -> Optional[pd.DataFrame]:
    if folder is None or not (folder / name).exists():
        return None
    return pd.read_csv(folder / name, **kw)


def _meta(folder: Optional[Path]) -> dict:
    """meta.json (the user's descriptions); the reliability description comes from reliability.json when step
    consensus wrote it (it travels with reliability.csv)."""
    if folder is None:
        return {}
    meta = json.loads((folder / 'meta.json').read_text()) if (folder / 'meta.json').exists() else {}
    rec = folder / 'reliability.json'
    if rec.exists():
        try:
            data = json.loads(rec.read_text())
        except (OSError, ValueError):
            data = None   # a damaged record: the report leaves the description out
        if isinstance(data, dict) and data.get('description'):
            meta['reliability'] = data['description']
    return meta


def _order(labels) -> List[str]:
    return [str(c) for c in _sorted_categories(pd.Series([str(x) for x in labels]).astype('category'))]


# --- clusters ---------------------------------------------------------------------------------------------------
def _pair_rows(table: pd.DataFrame, fdr: float, per_side: int) -> pd.DataFrame:
    """The strongest results beyond the fold change (FDR_treat < fdr) per group and direction, by |logFC|."""
    sig = table[table['FDR_treat'] < fdr]
    sig = sig.assign(_side=np.sign(sig['logFC']), _size=sig['logFC'].abs())
    keys = [c for c in ('group1', 'group2', 'cluster') if c in sig]
    return sig.sort_values('_size', ascending=False).groupby([*keys, '_side'], sort=False).head(per_side)


def cluster_payload(folder, logn, clusters: str, clean, meta: Optional[dict] = None) -> Optional[dict]:
    """The clusters stage's tables for the report: agreement between splits, the lineage of each cluster, and the
    cluster DGEs and GO (edgeR, camera). `folder` holds the stage's tables (docs/clusters.md); `meta` is the stage
    record (`uns['clusters…']['combine']` and settings). None when the tables are for other clusters."""
    if folder is None:
        return None
    folder = Path(folder)
    meta = dict(meta or {})
    for name in TEXT_SETTINGS:              # a caller without the stage settings (the GEP report): name the setting
        meta.setdefault(name, f'clusters_{name.replace(" ", "_")}')
    labels = _order(logn.obs[clusters].astype(str).unique())
    text = {c: str for c in ('group1', 'group2', 'cluster', 'starting cluster', 'cluster after rule 1', 'final cluster',
                             'merged into')}
    lin = _read(folder, 'lineage.csv', dtype=text)
    if lin is not None and not {'nuclei', 'cluster after rule 1', 'rule 3 (found in splits)'} <= set(lin.columns):
        print(f'WARNING: {folder} is not a clusters-stage tables folder (v1 cluster_checks?): the report has no '
              'cluster tab')
        return None
    if lin is not None:
        sizes = lin.groupby('final cluster')['nuclei'].sum()
        found = logn.obs[clusters].astype(str).value_counts()
        # sizes only: the tables hold no barcodes, so two labellings with the same sizes pass (the clusters report
        # reads the stage's own AnnData; a cNMF report must name the clusters column the tables came from)
        if set(sizes.index) != set(labels) or (sizes.reindex(found.index) != found).any():
            print(f'WARNING: the clusters in {folder} are not the clusters of this analysis ({clusters}): '
                  'the report has no cluster tab')
            return None
    fdr, lfc = float(meta.get('fdr', 0.05)), float(meta.get('lfc', 1))
    out = {'meta': meta, 'fdr': fdr, 'fold': round(2 ** lfc, 3), 'clusters': labels, 'labels': TESTS,
           'limits': {'de': DE_PER_SIDE, 'camera': CAMERA_PER_SIDE, 'unique': UNIQUE_GENES,
                      'closest': CLOSEST}}
    ari = _read(folder, 'ari.csv', index_col=0)
    if ari is not None:
        out['ari'] = {'splits': [str(s) for s in ari.index], 'z': [_num(r) for r in ari.to_numpy(dtype=float)]}
    summ = _read(folder, 'clusters_summary.csv', dtype=text)
    if lin is not None:
        jac = (summ.set_index('cluster after rule 1')['median best Jaccard'] if summ is not None
               else pd.Series(dtype=float))
        out['lineage'] = [[r['starting cluster'], int(r['nuclei']), r['cluster after rule 1'], int(r['found in']),
                           _num([jac.get(r['cluster after rule 1'], np.nan)])[0], r['rule 3 (found in splits)'],
                           r['final cluster']] for _, r in lin.iterrows()]
    res = _read(folder, 'splits_summary.csv')
    if res is not None:
        cols = [c for c in RESOLUTION_COLUMNS if c[0] in res and res[c[0]].notna().any()]
        out['unpaired'] = any(c[0] == UNPAIRED_ZERO for c in cols)   # the report's note on the reported-only count
        out['resolution_columns'] = [{'label': label, 'title': title} for _, _, label, title in cols]
        agg = {'sum': lambda x: int(x.sum()), 'median': lambda x: _num([x.median()])[0]}
        out['resolutions'] = [[_num([r])[0]] + [agg[how](g[col]) for col, how, _, _ in cols]
                              for r, g in res.groupby('resolution')]
    pairs = _read(folder, 'pair_summary.csv.gz', dtype=text)
    dge = _read(folder, 'dge_pairs.csv.gz', dtype=text)
    if pairs is None or dge is None:
        return out
    pairs = pairs[pairs['group1'].isin(labels) & pairs['group2'].isin(labels)].reset_index(drop=True)
    pi = {(a, b): i for i, (a, b) in enumerate(zip(pairs['group1'], pairs['group2'], strict=True))}
    shared = pairs['replicates_shared'] if 'replicates_shared' in pairs else pd.Series(np.nan, index=pairs.index)
    out['tests'] = sorted(pairs['test'].dropna().unique())
    top = _pair_rows(dge, fdr, DE_PER_SIDE)
    markers = _read(folder, 'dge_markers.csv.gz', dtype=text)
    mtop = _pair_rows(markers, fdr, DE_PER_SIDE) if markers is not None else None
    genes = sorted(set(top['gene']) | (set(mtop['gene']) if mtop is not None else set()))
    gi = {g: i for i, g in enumerate(genes)}
    columns = zip(pairs['group1'], pairs['group2'], pairs['total'], pairs['up_in_group1'], pairs['test'], shared,
                  strict=True)
    out['de'] = {'pairs': [[a, b, int(t), int(u), test, None if pd.isna(s) else int(s)]
                           for a, b, t, u, test, s in columns],
                 'genes': genes,
                 'rows': [[pi[(r.group1, r.group2)], gi[r.gene], *_num([r.logFC, r.logCPM, r.FDR_treat])]
                          for r in top.itertuples(index=False) if (r.group1, r.group2) in pi]}
    if mtop is not None:
        out['de']['rest'] = [[r.cluster, gi[r.gene], *_num([r.logFC, r.logCPM, r.FDR_treat])]
                             for r in mtop.itertuples(index=False)]
        out['de']['rest_total'] = {c: int(n) for c, n in markers[markers['FDR_treat'] < fdr]
                                   .groupby('cluster').size().items()}
    total = {p: pairs.loc[i, 'total'] for p, i in pi.items()}
    # closest clusters: the fewest genes beyond the fold change
    closest = {}
    for c in labels:
        near = sorted((int(total[p]), p[1] if p[0] == c else p[0]) for p in pi if c in p)[:CLOSEST]
        closest[c] = [[o, n] for n, o in near]
    out['closest'] = closest
    # dot plot genes: unique markers per cluster (largest smallest log FC first), and the top genes against the
    # closest clusters
    unique = {c: [] for c in labels}
    if markers is not None and 'unique' in markers:
        u = markers[markers['unique'].astype(str).str.lower() == 'true']
        for c in labels:
            unique[c] = list(u[u['cluster'] == c].sort_values('min_logFC_vs_others', ascending=False)['gene']
                             .head(UNIQUE_GENES))
    out['unique'] = unique
    near_genes = {}
    for c in labels:
        for o, _ in closest[c]:
            a, b = (c, o) if (c, o) in pi else (o, c)
            d = top[(top['group1'] == a) & (top['group2'] == b)]
            sign = 1 if a == c else -1                      # genes higher in c first
            near_genes[f'{c}|{o}'] = [list(d[np.sign(d['logFC']) == sign].head(CLOSEST_GENES)['gene']),
                                      list(d[np.sign(d['logFC']) == -sign].head(CLOSEST_GENES)['gene'])]
    out['near_genes'] = near_genes
    dot = sorted({g for v in unique.values() for g in v} | {g for v in near_genes.values() for s in v for g in s})
    lc = _read(folder, 'cluster_logcpm.csv.gz', index_col=0)
    if lc is not None and dot:
        lc.columns = [str(c) for c in lc.columns]
        dot = [g for g in dot if g in lc.index and g in logn.var_names]
        x = logn[:, dot].X
        lab = logn.obs[clusters].astype(str).to_numpy()
        pct = {c: np.asarray((x[lab == c] > 0).mean(axis=0)).ravel() * 100 for c in labels}
        out['dot'] = {'genes': dot,
                      'logcpm': {c: _num(lc.loc[dot, c].to_numpy()) if c in lc.columns else [None] * len(dot)
                                 for c in labels},
                      'pct': {c: _num(pct[c]) for c in labels}}
    cam = _read(folder, 'camera_go.csv.gz', dtype=text)
    if cam is not None and len(cam):
        cam = cam[cam['FDR'] < fdr].sort_values('p')
        cam = cam.groupby(['contrast', 'group1', 'group2', 'direction'], sort=False).head(CAMERA_PER_SIDE)
        pair = cam[cam['contrast'] == 'pair']
        rest = cam[cam['contrast'] == REST]
        out['camera'] = [[pi[(r.group1, r.group2)], clean(_go_name(r.set)), int(r.n_genes), r.direction, *_num([r.FDR])]
                         for r in pair.itertuples(index=False) if (r.group1, r.group2) in pi]
        out['camera_rest'] = [[r.group1, clean(_go_name(r.set)), int(r.n_genes), r.direction, *_num([r.FDR])]
                              for r in rest.itertuples(index=False)]
    return out


def _go_name(source: str) -> str:
    """'REGULATION OF X%GOBP%GO:0000001' -> 'Regulation Of X (0000001)', as the enrichment tables name GO sets."""
    return source.title().replace('%Gobp%Go:', ' (') + ')' if '%GOBP%GO:' in source else source


# --- programmes -------------------------------------------------------------------------------------------------
def knee_index(sorted_means: np.ndarray) -> int:
    """Number of clusters before the knee of cluster mean usages sorted high to low (Kneedle on the normalised curve).
    A curve that falls fast (convex): the clusters before the point furthest below the straight line from the first to
    the last value. A curve that stays high, then falls (concave): the clusters up to the point furthest above it,
    i.e. the last high one. At least 1."""
    y = np.asarray(sorted_means, dtype=float)
    if len(y) < 3 or y.max() == y.min():
        return 1
    x = np.linspace(0, 1, len(y))
    yn = (y - y.min()) / (y.max() - y.min())
    below, above = (1 - x) - yn, yn - (1 - x)          # distance below / above the line from (0, 1) to (1, 0)
    if above.max() > below.max():
        return int(np.argmax(above)) + 1
    return max(int(np.argmax(below)), 1)


def programme_payload(folder, adata, geps, clusters: str, age: str, replicate: Optional[str], results: Dict,
                      membership: pd.DataFrame, pval: float, min_cells: int, clean) -> dict:
    """Per GEP: reliability, eta², using clusters and the knee curve, programme genes (within-cluster rho), within-
    cluster enrichment, and usage deciles per cluster x age with replicate means. Parts without input are left out."""
    folder = Path(folder) if folder else None
    meta = _meta(folder)
    cut = float(meta.get('programme rho', PROGRAMME_RHO))
    rel = _read(folder, 'reliability.csv')
    eta = _read(folder, 'eta2.csv')
    using = _read(folder, 'using.csv', dtype={'using': str})
    within = _read(folder, 'within.csv.gz', dtype={'cluster': str})
    ulm = _read(folder, 'ulm_within.csv.gz', dtype={'cluster': str})
    obs = adata.obs
    lab = obs[clusters].astype(str)
    labels = _order(lab.unique())
    sizes = lab.value_counts()
    rows, curves, genes, terms = {}, {}, {}, {}
    for gep in geps:
        col = f'GEP_{gep}'
        means = obs[col].groupby(lab).mean()
        means = means[[c for c in means.index if sizes[c] >= min_cells]].sort_values(ascending=False)
        if using is not None and gep in set(using['gep']):
            used = [u for u in str(using.loc[using['gep'] == gep, 'using'].iloc[0]).split(';') if u and u != 'nan']
        else:
            used = list(means.index[:knee_index(means.to_numpy())])
        curves[str(gep)] = {'clusters': [str(c) for c in means.index], 'means': _num(means.to_numpy()), 'using': used}
        row = {'gep': int(gep), 'using': used}
        if rel is not None and gep in set(rel['gep']):
            r = rel[rel['gep'] == gep].iloc[0]
            row['reliability'] = {k: _num([r[k]])[0] for k in rel.columns if k != 'gep'}
        if eta is not None and gep in set(eta['gep']):
            row['eta2'] = _num([eta.loc[eta['gep'] == gep, 'eta2'].iloc[0]])[0]
        kept = membership[(membership['gep'] == gep) & membership['kept']]
        row['markers'] = int(len(kept))
        if within is not None:
            w = within[within['gep'] == gep]
            pos = w[w['within rho'] > cut]
            neg = w[w['within rho'] < -cut]
            row['programme'] = int(pos['gene'].nunique())
            row['against'] = int(neg['gene'].nunique())
            wide = w.pivot_table(index=['gene', 'score rank'], columns='cluster', values='within rho').reset_index()
            wide = wide.sort_values('score rank')
            cl = [c for c in _order(w['cluster'].unique())]
            genes[str(gep)] = {'clusters': cl, 'rows': [[g, int(rk), *_num([rr.get(c, np.nan) for c in cl])]
                                                        for g, rk, rr in ((r['gene'], r['score rank'], r) for _, r in wide.iterrows())]}
        # enrichment: within-cluster (per using cluster) and score-based, per database
        t = {}
        for db, table in results.items():
            sb = table[table['gep'] == gep]
            if 'padj' in sb:
                sb = sb[sb['padj'] < pval]
            sb = sb.loc[sb['score'].abs().sort_values(ascending=False).index[:WITHIN_SETS]]
            entry = {'score': [[clean(s), *_num([sc, q])] for s, sc, q in zip(sb['geneset'], sb['score'], sb.get('padj', sb['pval']))]}
            if ulm is not None:
                u = ulm[(ulm['gep'] == gep) & (ulm['db'] == db) & (ulm['padj'] < pval)]
                entry['within'] = {}
                for c, d in u.groupby('cluster'):
                    d = d.loc[d['score'].abs().sort_values(ascending=False).index[:WITHIN_SETS]]
                    entry['within'][str(c)] = [[clean(s), *_num([sc, q])] for s, sc, q in zip(d['set'], d['score'], d['padj'])]
            t[db] = entry
        terms[str(gep)] = t
        row['top_score'] = [x[0] for x in t.get('gobp', {}).get('score', []) if x[1] and x[1] > 0][:3]
        within_top = sorted((x for c in used for x in t.get('gobp', {}).get('within', {}).get(c, []) if x[1] and x[1] > 0),
                            key=lambda x: -x[1])
        row['top_within'] = list(dict.fromkeys(x[0] for x in within_top))[:3]
        rows[str(gep)] = row
    return {'meta': meta, 'cut': cut, 'rows': rows, 'curves': curves, 'genes': genes, 'terms': terms,
            'usage': usage_deciles(adata, geps, clusters, age, replicate, min_cells, labels, clean)}


def usage_deciles(adata, geps, clusters, age, replicate, min_cells, labels, clean) -> dict:
    """Per GEP, cluster and age: the deciles of usage over every cell (10th to 90th percentile), the median, the
    number of cells, and the mean usage of each replicate (groups with fewer than `min_cells` cells are left out)."""
    obs = adata.obs
    lab = obs[clusters].astype(str).to_numpy()
    ages = [str(a) for a in _sorted_categories(obs[age])]
    ag = obs[age].astype(str).to_numpy()
    rep = obs[replicate].astype(str).to_numpy() if replicate else None
    qs = np.arange(10, 100, 10)
    groups = []
    for c in labels:
        for a in ages:
            idx = np.flatnonzero((lab == c) & (ag == a))
            if len(idx) >= min_cells:
                groups.append((c, a, idx))
    data = {}
    for gep in geps:
        v = obs[f'GEP_{gep}'].to_numpy(dtype=float)
        out = []
        for c, a, idx in groups:
            x = v[idx]
            reps = []
            if rep is not None:
                s = pd.Series(x).groupby(rep[idx]).agg(['mean', 'size'])
                reps = [[clean(k), *_num([m]), int(n)] for k, (m, n) in s.iterrows() if n >= min_cells]
            out.append([*_num(np.percentile(x, qs)), int(len(x)), reps])
        data[str(gep)] = out
    return {'groups': [[c, a] for c, a, _ in groups], 'ages': ages, 'clusters': labels, 'data': data,
            'replicate': replicate}
