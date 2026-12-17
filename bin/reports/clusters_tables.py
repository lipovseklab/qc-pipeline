"""Report data from the clusters stage: count-split clusters, their DGEs and GO.

The stage's tables folder (see docs/stages/clusters.md, "Outputs"): ari.csv, lineage.csv, clusters_summary.csv,
splits_summary.csv, pair_summary.csv.gz, dge_pairs.csv.gz, dge_markers.csv.gz, camera_go.csv.gz, cluster_logcpm.csv.gz

Every file is optional: the report shows what is there. Values are trimmed for the report (top genes and gene sets per
contrast); the folder keeps the full tables.
"""
from __future__ import annotations

import logging
from pathlib import Path
from typing import List, Optional

import numpy as np
import pandas as pd

from .summaries import _sorted_categories

log = logging.getLogger(__name__)

DE_PER_SIDE = 60          # genes per direction and contrast kept in the report (glmTreat FDR < 0.05, by |logFC|)
CAMERA_PER_SIDE = 40      # GO sets per direction and contrast (FDR < 0.05)
UNIQUE_GENES = 4          # unique markers per cluster in the marker dot plot
CLOSEST = 3               # closest clusters: fewest genes beyond 2-fold
CLOSEST_GENES = 6         # genes per direction in a closest-cluster dot plot

# the test labels bin/clusters_edger.R writes in the `test` column (it defines the same strings); the report reads
# them from the payload, so the page has no copy of its own
TESTS = {'paired': 'paired', 'across': 'across replicates', 'nucleus': 'nucleus-level',
         'none': 'sharing no replicate (cannot be tested)'}
REST = 'vs rest'          # the camera contrast of a cluster against the rest (clusters_edger.R)
# the report's start-resolution table: (splits_summary.csv column, sum or median over the splits, label, hover note).
# A column that is empty for every split (the two across-replicates columns without a replicate column) is left out.
# The two across-replicates columns come from clusters.py combine (reported only; the merge rule ignores them):
UNPAIRED_ZERO = 'across-replicates pairs sharing a replicate, 0 genes (would merge if tested)'
NO_SHARED = 'across-replicates pairs sharing no replicate (cannot be tested)'
RESOLUTION_COLUMNS = [
    ('clusters', 'median', 'clusters (median of splits)', ''),
    ('pairs tested', 'sum', 'pairs tested', ''),
    ('pairs merged', 'sum', 'pairs merged', ''),
    ('pairs not tested', 'sum', 'pairs not tested', 'fewer shared replicates than the minimum, or too few nuclei'),
    (UNPAIRED_ZERO, 'sum', 'shared replicate: 0 genes',
     'pairs the merge rule does not test (1 or more shared replicates, but fewer than the minimum) with 0 genes '
     'beyond the fold change. They would merge at a lower minimum. Reported only: the merge rule does not merge them'),
    (NO_SHARED, 'sum', 'no shared replicate',
     'pairs whose clusters share no replicate with enough nuclei in both: no test is possible at any minimum'),
]
TEXT_SETTINGS = ('min replicates', 'min nuclei', 'max nuclei')   # stage settings the report text quotes


def _num(values, digits=3):
    return [None if v is None or not np.isfinite(v) else float(f'{v:.{digits}g}')
            for v in np.asarray(values, dtype=float)]


def _read(folder: Optional[Path], name: str, **kw) -> Optional[pd.DataFrame]:
    if folder is None or not (folder / name).exists():
        return None
    return pd.read_csv(folder / name, **kw)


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
    cluster DGEs and GO (edgeR, camera). `folder` holds the stage's tables (docs/stages/clusters.md); `meta` is the
    stage record (`uns['clusters…']['combine']` and settings). None when the tables are for other clusters."""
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
        log.warning(f'{folder} is not a clusters-stage tables folder (v1 cluster_checks?): the report has no '
                    'cluster tab')
        return None
    if lin is not None:
        sizes = lin.groupby('final cluster')['nuclei'].sum()
        found = logn.obs[clusters].astype(str).value_counts()
        # sizes only: the tables hold no barcodes, so two labellings with the same sizes pass (the clusters report
        # reads the stage's own AnnData; a cNMF report must name the clusters column the tables came from)
        if set(sizes.index) != set(labels) or (sizes.reindex(found.index) != found).any():
            log.warning(f'the clusters in {folder} are not the clusters of this analysis ({clusters}): '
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
        # the table labels of the across-replicates columns, quoted by the report's notes (a note for each column there)
        label_of = {c[0]: c[2] for c in cols}
        unpaired = {'zero': label_of.get(UNPAIRED_ZERO), 'none': label_of.get(NO_SHARED)}
        out['unpaired'] = unpaired if any(unpaired.values()) else None
        out['resolution_columns'] = [{'label': label, 'title': title} for _, _, label, title in cols]
        # a resolution after the start resolution is not tested: its test columns are empty (None, not 0)
        agg = {'sum': lambda x: int(x.sum()) if x.notna().any() else None, 'median': lambda x: _num([x.median()])[0]}
        out['resolutions'] = [[_num([r])[0]] + [agg[how](g[col]) for col, how, _, _ in cols]
                              for r, g in res.groupby('resolution')]
    pairs = _read(folder, 'pair_summary.csv.gz', dtype=text)
    dge = _read(folder, 'dge_pairs.csv.gz', dtype=text)
    if pairs is None or dge is None:
        return out
    pairs = pairs[pairs['group1'].isin(labels) & pairs['group2'].isin(labels)].reset_index(drop=True)
    # pairs sharing no replicate were not tested (NA counts): listed per cluster, not as contrasts
    untested = pairs['test'] == TESTS['none']
    out['not_tested'] = {c: sorted({b if a == c else a for a, b in zip(pairs.loc[untested, 'group1'],
                                                                       pairs.loc[untested, 'group2'], strict=True)
                                    if c in (a, b)}, key=labels.index) for c in labels}
    pairs = pairs[~untested].reset_index(drop=True)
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
    rep_col = meta.get('replicate')
    out['replicates'] = int(logn.obs[rep_col].nunique()) if rep_col and rep_col in logn.obs else None
    out['replication'] = replication_warning(out)
    return out


THIN_SHARE = 0.5        # more than this share of the tested pairs across replicates: the warning on the DE tabs


def replication_warning(cc: dict) -> Optional[str]:
    """The warning at the top of the cluster tabs when replication is thin: no replicate column (nucleus-level
    tests), fewer replicates in the scope than clusters_min_replicates (no pair can be tested for merging), or most
    tested pairs across replicates (cluster and replicate confounded). None otherwise."""
    meta = cc.get('meta') or {}
    rep = meta.get('replicate') or 'replicate'
    pairs = (cc.get('de') or {}).get('pairs') or []
    n, need = cc.get('replicates'), meta.get('min replicates')
    if n is not None and need is not None and n < int(need):
        return (f'Too few {rep}s: this scope has {n}, and the merge rule needs pairs that share at least '
                f'{need} (clusters_min_replicates). The merge rule merged no pair. Pairs that share fewer {rep}s are '
                f'tested and reported, but cannot merge. Cluster selection still applies.'
                + ('' if pairs else ' There are no cluster DGEs.'))
    if meta.get('test') == TESTS['nucleus'] or (pairs and all(p[4] == TESTS['nucleus'] for p in pairs)):
        return ('No replicate column: each nucleus is one sample, so p-values and FDRs are underestimated: they are '
                'reported as smaller than the data support (nuclei of one animal are not independent). Use them to '
                'rank genes, not as proof of a difference.')
    across = sum(p[4] == TESTS['across'] for p in pairs)
    if pairs and across / len(pairs) > THIN_SHARE:
        return (f'{across} of {len(pairs)} cluster pairs share fewer than {meta.get("min replicates")} {rep}s, so '
                f'cluster and {rep} are confounded: a gene difference between them can also be a {rep} difference. '
                f'Read these gene lists as descriptive, and check key genes in each {rep}.')
    return None


def _go_name(source: str) -> str:
    """'REGULATION OF X%GOBP%GO:0000001' -> 'Regulation Of X (0000001)', as the enrichment tables name GO sets."""
    return source.title().replace('%Gobp%Go:', ' (') + ')' if '%GOBP%GO:' in source else source
