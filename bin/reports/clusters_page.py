"""The clusters report: one self-contained HTML page per scope of the clusters stage.

It uses the page of the cNMF report (templates/report.js, the shared panels in _shared.html.j2) without the programme
tabs: Overview, Projection, TopOMetry, Explore obs, Clusters, Methods, Provenance, References.

Inputs: the stage's AnnData of the scope (bin/clusters.py finish) and its tables folder
(reports.clusters_tables.cluster_payload).
"""
from __future__ import annotations

import json
from typing import Optional

import numpy as np
import pandas as pd

from . import clusters_tables
from . import qc_page
from .summaries import _sorted_categories
from .references import cite, inside, plotting
from .report import (DARKPUR, DEEPPUR, MISSING, RAMPS, _cells, _optional_tab, classify_obs, clean_label,
                     render_page, subsample)

def key(thing: str, scope: str) -> str:
    """<thing>_<scope>, or <thing> for the whole data (core.contracts.key; repeated so reports has no core import)."""
    return f'{thing}_{scope}' if scope else thing


def plain(value):
    """A value read from uns as plain JSON values: h5ad gives numpy arrays and numpy scalars back."""
    if isinstance(value, dict):
        return {str(k): plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, np.ndarray)):
        return [plain(v) for v in value]
    if isinstance(value, np.generic):
        return value.item()
    return value


def cluster_names(obs: pd.DataFrame, clusters: str, names: dict) -> dict:
    """Cluster -> 'cluster · its describe values (share)', or the cluster alone. `names` is the record's `names`
    (bin/clusters.py describe), so the report and the tables name the clusters the same way."""
    names = names or {}
    return {c: f'{c} · {clean_label(names[c])}' if names.get(c) else c for c in obs[clusters].astype(str).unique()}


def projection_columns(columns: dict, *names: str) -> list:
    """The Projection tab's maps: the given obs columns in order, each once, if the report keeps them."""
    return [c for c in dict.fromkeys(names) if c and c in columns]


def maps_fact(n_obs: int, take) -> list:
    """The 'Nuclei in the maps' key number, only when the maps show a sample of the nuclei (more than --max-cells)."""
    return [['Nuclei in the maps (a sample)', f'{len(take):,}']] if len(take) < n_obs else []


def overview(adata, clusters: str, replicate: str, meta: dict, cc: Optional[dict], take) -> dict:
    """Key numbers, warnings and tables of the Overview tab."""
    obs = adata.obs
    order = [str(c) for c in _sorted_categories(obs[clusters])]
    lab = obs[clusters].astype(str)
    support_col = key('cluster_support', meta.get('scope', ''))
    support = obs[support_col] if support_col in obs else None
    ari = meta.get('medoid mean ARI')
    ari = f'{ari:.2f}' if isinstance(ari, (int, float)) else ari or ''
    facts = [['Nuclei', f'{adata.n_obs:,}'], *maps_fact(adata.n_obs, take), ['Genes', f'{adata.n_vars:,}'],
             ['Final clusters', f'{len(order)}'], ['Start resolution', f'{meta.get("start resolution", "")}'],
             ['Medoid split (mean ARI)', f'{meta.get("medoid split", "")} ({ari})'],
             ['Tests', ', '.join(cc['tests']) if cc and cc.get('tests') else meta.get('test', '')]]
    warnings = []
    if cc and cc.get('replication'):                    # thin replication: the same text as on the cluster tabs
        warnings.append(cc['replication'])
    elif meta.get('test') == clusters_tables.TESTS['nucleus']:
        warnings.append('No replicate column: the cluster tests use one sample per nucleus. p-values are smaller than '
                        'with replicates, because nuclei of one animal are not independent.')
    if meta.get('start resolution found') is False:
        warnings.append(f'At no resolution tried ({meta.get("resolutions tried")}) did half the splits merge a pair: '
                        'the last resolution is used. Try higher resolutions.')
    if cc and cc.get('de'):
        across = sum(1 for p in cc['de']['pairs'] if p[4] == clusters_tables.TESTS['across'])
        if across and not cc.get('replication'):
            warnings.append(f'{across} cluster pairs share fewer than {cc["meta"]["min replicates"]} replicates. '
                            'For these pairs, a gene difference can come from the replicates, not the clusters. '
                            f'The gene tables label them "{clusters_tables.TESTS["across"]}".')
    if cc is not None and 'camera' not in cc:
        warnings.append('No GO results: the run had no GO gene sets, or none of 15-500 tested genes.')
    sizes = lab.value_counts()
    rows = [[c, int(sizes.get(c, 0)), round(100 * sizes.get(c, 0) / max(adata.n_obs, 1), 1)] for c in order]
    header = [clusters, 'nuclei', '% of nuclei']
    if support is not None:
        sup = support.groupby(lab).first()
        header.append(f'found in (of {meta.get("splits", "")} splits)')
        rows = [r + [int(round(sup.get(r[0], np.nan) * meta.get('splits', 0)))] for r in rows]
    tables = [{'title': 'Nuclei by cluster', 'header': header, 'rows': rows}]
    tables.append({'title': 'Clusters by step', 'header': ['step', 'clusters'],
                   'rows': [['start (medoid split)', meta.get('clusters at start', '')],
                            ['after the merge rule', meta.get('clusters after rule 1', '')],
                            ['final (after cluster selection)', meta.get('clusters final', '')]],
                   'note': ['Merge rule: neighbours with 0 genes beyond the fold change merge.',
                            'Cluster selection: clusters that enough splits find stay.']})
    if replicate and replicate in obs:
        ct = pd.crosstab(obs[replicate].astype(str), lab)
        tables.append({'title': f'Nuclei by {replicate}', 'header': [replicate, 'nuclei', 'clusters present'],
                       'rows': [[r, int(ct.loc[r].sum()), int((ct.loc[r] > 0).sum())]
                                for r in [str(x) for x in _sorted_categories(obs[replicate])]]})
    return {'facts': facts, 'tables': tables, 'warnings': warnings}


def topometry(adata, rec: dict, scope: str, clusters: str, take) -> Optional[dict]:
    """The TopOMetry tab from the stage record (scores, intrinsic dimension, maps coloured by cluster)."""
    if rec.get('evaluation') is None:
        return None
    ev = rec['evaluation']
    ev = ev if isinstance(ev, pd.DataFrame) else pd.DataFrame(ev)
    embeds = {m: np.asarray(adata.obsm[key(f'X_{m}', scope)]) for m in np.atleast_1d(rec.get('maps', []))
              if key(f'X_{m}', scope) in adata.obsm}
    local = rec.get('local_id') or None
    colour = qc_page._cat(adata.obs[clusters].iloc[take], adata.uns.get(f'{clusters}_colors'))
    out = qc_page.topometry(ev, json.loads(rec.get('global_id') or '{}'),
                       adata.obs[local] if local and local in adata.obs else None, embeds, take, colour)
    out.update(basis=rec.get('basis'), projection=rec.get('projection'),
               basis_setting=rec.get('basis_setting', rec.get('topometry_settings', {}).get('basis', 'auto')),
               basis_rule=rec.get('basis_rule', ''), **qc_page.eigen(rec.get('eigen')))
    return out


def build_payload(adata, tables, *, scope: str = '', replicate: str = '', sample: str = '',
                  max_cells: int = 30000) -> dict:
    """Everything the clusters report shows, as JSON-ready values."""
    record = key('clusters', scope)
    rec = plain(dict(adata.uns.get(record, {})))
    cols = rec.get('columns', {})
    clusters = cols.get('cluster', key('cluster', scope))
    settings = dict(rec.get('settings', {}))
    meta = {**dict(rec.get('combine', {})), 'scope': scope, 'replicate': replicate, 'graph basis': rec.get('basis'),
            'dispersion': dict(rec.get('dispersion', {})), 'dge settings': dict(rec.get('dge settings', {})),
            **{k.removeprefix('clusters_').replace('_', ' '): v for k, v in settings.items()}}
    take = subsample(adata.obs[clusters], max_cells)
    columns, excluded = classify_obs(adata.obs, (replicate, sample))
    projection = cols.get('projection', key('X_projection', scope))
    summary = projection_columns(columns, clusters, replicate, sample)
    cc = clusters_tables.cluster_payload(tables, adata, clusters, clean_label, meta)
    return {
        'ramps': RAMPS, 'missing': MISSING, 'accent': {'light': DARKPUR, 'dark': '#ba82ff'}, 'deep': DEEPPUR,
        'projection_columns': summary, 'cluster_column': clusters,
        'cells': _cells(adata, adata, [], projection, columns, {}, take),
        'cluster_checks': cc,
        'cluster_names': cluster_names(adata.obs, clusters, rec.get('names')),
        'cluster_clean': {str(c): clean_label(c) for c in adata.obs[clusters].astype(str).unique()},
        'overview': overview(adata, clusters, replicate, meta, cc, take),
        'excluded': [[c, why] for c, why in excluded],
        'topometry': _optional_tab('TopOMetry', topometry, adata, rec, scope, clusters, take),
        'subsampled': bool(len(take) < adata.n_obs),
        'record': record,
    }


def references(payload: dict, versions: dict, leiden: str = 'igraph') -> list:
    # count splitting: the pipeline's own code, the method of the papers
    tools = {'count splitting': (None, 'emulated'), 'TopOMetry': (versions.get('topometry'), 'used'),
             'hnswlib': (versions.get('hnswlib'), 'used'), 'igraph': (versions.get('igraph'), 'used'),
             # qc_leiden: igraph's own Leiden, or the leidenalg package
             'Leiden': (versions.get('leidenalg') if leiden == 'leidenalg'
                        else inside('igraph', versions.get('igraph')), 'used'),
             'edgeR': (versions.get('edgeR'), 'used'), 'TREAT': (inside('edgeR', versions.get('edgeR')), 'used')}
    if (payload.get('cluster_checks') or {}).get('camera') is not None:
        tools['camera'] = (versions.get('limma'), 'used')
    topo = payload.get('topometry') or {}
    shown = [m.get('name', '') for m in topo.get('maps', [])] + [str(topo.get('projection') or '')]
    if any('PaCMAP' in m for m in shown):          # a PaCMAP map is in the report (topometry.py --projections)
        tools['PaCMAP'] = (versions.get('pacmap'), 'used')
    tools.update({'Scanpy': (versions.get('scanpy'), 'used'), 'anndata': (versions.get('anndata'), 'used'),
                  **plotting()})
    return cite(tools)


def r_versions(fit_info: str) -> dict:
    """edgeR and limma versions from the first line of fit_info.txt ('edgeR 4.8.2 limma 3.66.0 R version …')."""
    words = (fit_info or '').split('\n', 1)[0].split()
    return {name: words[i + 1] for i, name in enumerate(words[:-1]) if name in ('edgeR', 'limma')}


def render(payload: dict, title: str, run: dict, versions: dict) -> str:
    leiden = run.get('settings', {}).get('qc_leiden', 'igraph')
    return render_page('clusters_report.html.j2', 'report.js', payload, title, run,
                       references(payload, versions, leiden))
