"""Report data from cluster checks (count-split clusters and their differential expression) and GEP checks (reliability,
eta², using clusters, within-cluster gene correlations and enrichment).

Both are optional folders of tables (see docs/clusters.md and docs/cnmf-reference.md, "GEP checks"):

cluster_checks/  ari.csv, clusters.csv, pairwise_de.csv.gz, camera.csv.gz, unique_markers.csv, logcpm.csv, meta.json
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
def cluster_payload(folder, logn, clusters: str, clean) -> Optional[dict]:
    """ARI between splits, cluster reproducibility, and the pairwise differential expression (edgeR) for the report."""
    if folder is None:
        return None
    folder = Path(folder)
    # the tables are keyed by the count-split clusters: the analysis clusters must be the same clustering
    final = _read(folder, 'clusters_countsplit.csv', index_col=0, dtype=str)
    if final is not None:
        lab = logn.obs[clusters].astype(str)
        assigned = final.iloc[:, 0].reindex(lab.index)          # extra labels outside the analysis are fine
        if assigned.isna().any() or (lab != assigned).any():
            print(f'WARNING: the clusters of this analysis ({clusters}) are not the count-split clusters in {folder}: '
                  f'the report has no cluster tab. Use cluster_labels: <that folder>/clusters_countsplit.csv and '
                  f'clusters: clusters_countsplit, or cluster_checks: none')
            return None
    out = {'meta': _meta(folder)}
    # the thresholds the check run used (meta.json), so counts and labels match it
    fdr, lfc = float(out['meta'].get('fdr', 0.05)), float(out['meta'].get('lfc', 1))
    out['fdr'], out['fold'] = fdr, round(2 ** lfc, 3)
    ari = _read(folder, 'ari.csv', index_col=0)
    if ari is not None:
        out['ari'] = {'splits': [str(s) for s in ari.index], 'z': [_num(r) for r in ari.to_numpy(dtype=float)]}
    lin = _read(folder, 'lineage.csv', dtype={'starting cluster': str, 'cluster after step 1': str, 'final cluster': str})
    if lin is not None:
        found_col = next(c for c in lin.columns if c.startswith('found in (of'))
        out['meta'].setdefault('splits', int(found_col.split('of ')[1].rstrip(')')))
        out['lineage'] = [[r['starting cluster'], int(r['cells']), r['cluster after step 1'], int(r[found_col]),
                           _num([r['median best Jaccard']])[0], r['step 2: kept'], r['final cluster']] for _, r in lin.iterrows()]
    labels = _order(logn.obs[clusters].astype(str).unique())
    out['clusters'] = labels
    pw = _read(folder, 'pairwise_de.csv.gz', dtype={'a': str, 'b': str})
    if pw is None:
        return out
    sig = pw[pw['FDR_treat'] < fdr]
    counts = sig.assign(up_a=sig['logFC'] > 0).groupby(['a', 'b'])['up_a'].agg(['sum', 'size'])
    pairs = [(a, b) for a, b in pw[['a', 'b']].drop_duplicates().itertuples(index=False)]
    total = {(a, b): int(counts.loc[(a, b), 'size']) if (a, b) in counts.index else 0 for a, b in pairs}
    up_a = {(a, b): int(counts.loc[(a, b), 'sum']) if (a, b) in counts.index else 0 for a, b in pairs}
    # top genes per direction and pair
    sig = sig.assign(side=np.sign(sig['logFC']), size=sig['logFC'].abs())
    top = sig.sort_values('size', ascending=False).groupby(['a', 'b', 'side'], sort=False).head(DE_PER_SIDE)
    genes = sorted(set(top['gene']))
    gi = {g: i for i, g in enumerate(genes)}
    pi = {p: i for i, p in enumerate(pairs)}
    out['de'] = {'pairs': [[a, b, total[(a, b)], up_a[(a, b)]] for a, b in pairs], 'genes': genes,
                 'rows': [[pi[(r.a, r.b)], gi[r.gene], *_num([r.logFC, r.logCPM, r.FDR_treat])]
                          for r in top.itertuples(index=False)]}
    # closest clusters: fewest genes beyond 2-fold
    closest = {}
    for c in labels:
        near = sorted(((total[p], p[1] if p[0] == c else p[0]) for p in pairs
                       if c in p and (p[1] if p[0] == c else p[0]) in labels))[:CLOSEST]
        closest[c] = [[o, n] for n, o in near]
    out['closest'] = closest
    # dot plot genes: unique markers per cluster, and the top genes of each cluster against its closest clusters
    uniq = _read(folder, 'unique_markers.csv', dtype={'cluster': str})
    unique = {}
    if uniq is not None:
        for c in labels:
            unique[c] = list(uniq[uniq['cluster'] == c].sort_values('rank')['gene'].head(UNIQUE_GENES))
    out['unique'] = unique
    near_genes = {}
    for c in labels:
        for o, _ in closest[c]:
            a, b = (c, o) if (c, o) in pi else (o, c)
            d = top[(top['a'] == a) & (top['b'] == b)]
            sign = 1 if a == c else -1                      # genes higher in c first
            up = d[np.sign(d['logFC']) == sign].head(CLOSEST_GENES)['gene']
            down = d[np.sign(d['logFC']) == -sign].head(CLOSEST_GENES)['gene']
            near_genes[f'{c}|{o}'] = [list(up), list(down)]
    out['near_genes'] = near_genes
    dot = sorted({g for v in unique.values() for g in v} | {g for v in near_genes.values() for s in v for g in s})
    lc = _read(folder, 'logcpm.csv', index_col=0)
    if lc is not None and dot:
        lc.columns = [str(c) for c in lc.columns]
        dot = [g for g in dot if g in lc.index and g in logn.var_names]
        sub = logn[:, dot]
        lab = logn.obs[clusters].astype(str).to_numpy()
        x = sub.X
        pct = {c: np.asarray((x[lab == c] > 0).mean(axis=0)).ravel() * 100 for c in labels}
        out['dot'] = {'genes': dot,
                      'logcpm': {c: _num(lc.loc[dot, c].to_numpy()) if c in lc.columns else [None] * len(dot) for c in labels},
                      'pct': {c: _num(pct[c]) for c in labels}}
    cam = _read(folder, 'camera.csv.gz', dtype={'a': str, 'b': str})
    if cam is not None:
        cam = cam[cam['FDR'] < fdr].sort_values('PValue').groupby(['a', 'b', 'Direction'], sort=False).head(CAMERA_PER_SIDE)
        out['camera'] = [[pi[(r.a, r.b)], clean(_go_name(r.set)), int(r.NGenes), r.Direction, *_num([r.FDR])]
                         for r in cam.itertuples(index=False) if (r.a, r.b) in pi]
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
