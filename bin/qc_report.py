#!/usr/bin/env python3
"""The QC report: one self-contained HTML page from the AnnData the outliers stage writes (or the qc stage, when the
run stops there). Tabs: Steps, CellBender (when it ran), Doublets, Outliers (when they ran), TopOMetry, Clusters,
Methods, Provenance.

Everything comes from the AnnData: the step records in uns['qc']['steps'], CellBender's tables in uns['cellbender'],
the doublet calls, the outlier labels (obs qc_<rule>, qc_first_fail) and limits (uns['outliers']), and TopOMetry's
choices and scores (uns['qc']). gep_lib/qc.py builds the payload; it names metrics as the report's script does
(mread_count, gene_count, tscp_count, pct_counts_mito), so this script maps the run's own names onto those.

Writes qc_report.html in the current directory.
"""
import argparse
import datetime
import json
import logging
import sys
from importlib.metadata import version
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))   # bin/ modules, wherever this runs from
from gep_lib import qc  # noqa: E402
from gep_lib.references import cite  # noqa: E402
from gep_lib.report import render_page  # noqa: E402

log = logging.getLogger('qc_report')

# the report's own metric names (gep_lib/qc.py, qc_report.js) for each v2 metric
REPORT_NAME = {'reads': 'mread_count', 'genes': 'gene_count', 'transcripts': 'tscp_count'}
# outlier rules as the report names them, in the order of bin/core/outliers.py RULES
RULE_NAME = {'doublet': 'doublet', 'reads': 'mread_count', 'genes': 'gene_count', 'reads_max': 'reads_max',
             'mito': 'pct_counts_mito', 'rrna': 'pct_rrna'}
METHOD_NAME = {'scdblfinder': 'scDblFinder', 'vaeda': 'vaeda'}
RULE_LABEL = {'reads': 'reads', 'genes': 'genes', 'reads_max': 'reads cap', 'mito': 'mito %', 'rrna': 'rRNA %'}
# colours of the nuclei on the TopOMetry maps when coloured by what happened to them
FATE_COLOUR = {'kept': '#cfcfcf', 'doublet': '#500778', 'removed: reads': '#e2001a', 'removed: genes': '#ea7600',
               'removed: reads cap': '#a50026', 'removed: mito %': '#0097a9', 'removed: rRNA %': '#9d5cb8'}


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--adata', required=True, help='AnnData from the outliers stage (or the qc stage)')
    p.add_argument('--batch', required=True, help='obs column of the processing batch (e.g. plate)')
    p.add_argument('--sample', required=True, help='obs column of the sample')
    p.add_argument('--metrics', required=True,
                   help='JSON {reads, transcripts, genes}: the obs columns of the per-nucleus metrics')
    p.add_argument('--well', default='', help='obs column of the doublet unit drawn as a grid (e.g. a well); optional')
    p.add_argument('--colour-by', default='', help='more obs columns to colour the cluster maps by, comma-separated')
    p.add_argument('--max-cells', type=int, default=30000, help='nuclei drawn on maps (a sample; display limit)')
    p.add_argument('--version', default='', help='pipeline version, for Provenance')
    p.add_argument('--command', default='', help='the pipeline command line, for Provenance')
    p.add_argument('--out', default='qc_report.html')
    return p


def methods_text(doublets: dict) -> str:
    """The doublet methods that ran, by name ('scDblFinder and vaeda')."""
    return ' and '.join(METHOD_NAME.get(m, m) for m in doublets.get('methods', []))


def report_obs(adata: ad.AnnData, metrics: dict) -> pd.DataFrame:
    """obs with the report's metric names added (the run's own columns stay)."""
    obs = adata.obs.copy()
    for key, name in REPORT_NAME.items():
        if metrics.get(key) and metrics[key] in obs:
            obs[name] = obs[metrics[key]].astype(float)
    if 'pct_mito' in obs:
        obs['pct_counts_mito'] = obs['pct_mito'].astype(float)
    return obs


def outlier_tables(obs: pd.DataFrame, settings: dict, limits: pd.DataFrame) -> tuple:
    """The outlier labels and limits as gep_lib.qc.outliers() reads them: (thresholds, flags, rules)."""
    tested = [r for r in RULE_NAME if r != 'doublet' and f'qc_{r}' in obs and (obs[f'qc_{r}'] != 'not tested').any()]
    flags = pd.DataFrame({RULE_NAME[r]: (obs[f'qc_{r}'] == 'fail').to_numpy()
                          for r in ['doublet'] + tested}, index=obs.index)
    flags['any'] = ~obs['qc_pass'].astype(bool).to_numpy()
    th = limits.assign(cluster=limits['cluster'].astype(str)).set_index('cluster')
    out = pd.DataFrame(index=th.index)
    if 'reads' in tested:
        # the drawn upper limit of reads is the lower of the MAD limit and the reads cap
        cap = settings.get('reads_max') or np.inf
        out['mread_count_low'] = th['reads_low']
        out['mread_count_high'] = np.minimum(th['reads_high'], cap)
    out['gene_count_low'], out['gene_count_high'] = th['genes_low'], th['genes_high']
    out['pct_counts_mito_low'], out['pct_counts_mito_high'] = None, settings.get('mito_max')
    if 'rrna' in tested:
        out['pct_rrna_low'], out['pct_rrna_high'] = None, settings.get('rrna_max')
    return out, flags, tested


def rule_text(rule: str, s: dict) -> str:
    """One outlier rule in words, from the settings it ran with."""
    scale = f'{s["transform"]}(value)' if s.get('transform') not in (None, '', 'none') else 'the value'
    return {'reads': f'outside median ± {s["nmads"]:g} MADs of {scale}',
            'genes': f'outside median ± {s["nmads"]:g} MADs of {scale}, from the nuclei that pass the reads rules',
            'reads_max': f'above {s["reads_max"]:,.0f}',
            'mito': f'above {s["mito_max"]:g}%',
            'rrna': f'above {s["rrna_max"]:g}% (nuclear rRNA genes, see Methods)'}[rule]


def stats(o: pd.DataFrame, metrics: dict) -> tuple:
    """nuclei, reads, median genes, median transcripts of the nuclei in `o`."""
    reads = int(o[metrics['reads']].sum()) if metrics.get('reads') else None
    med = lambda m: float(o[metrics[m]].median()) if metrics.get(m) and len(o) else None   # noqa: E731
    return len(o), reads, med('genes'), med('transcripts')


def step_rows(adata: ad.AnnData, obs: pd.DataFrame, batch: str, metrics: dict, tested: list, settings: dict,
              ambient: dict, scope=None) -> list:
    """The Steps table for all nuclei (scope None) or one batch: [step, what, settings, in, out, removed, reads,
    median genes, median transcripts]. The first rows come from the records the stages wrote; the rest are counted
    from the labels. Outlier rows chain: a nucleus counts under the first rule it fails."""
    records = json.loads(adata.uns['qc']['steps'])
    cb = adata.uns.get('cellbender')
    mf = adata.uns['qc'].get('minimal_filter', {})
    what = {'minimal filter': ('Removes nuclei with too few genes, then genes in too few nuclei',
                               f'genes ≥ {mf.get("min_genes")} per nucleus; genes in ≥ {mf.get("min_cells")} nuclei')}
    if cb is not None:
        what[records[0]['step']] = ('CellBender gives each barcode a cell probability; the counts stay raw',
                                    f'cell probability > {cb["min_probability"]:g}')
    rows, before = [], None
    for rec in records:
        st = rec['all'] if scope is None else rec['batches'].get(scope)
        if st is None:
            continue
        w, s = what.get(rec['step'], ('The input AnnData', ''))
        n = st['nuclei']
        rows.append([rec['step'], w, s, before, n, None if before is None else before - n, st['reads'],
                     st['median_genes'], st['median_transcripts']])
        before = n
    sel = np.ones(len(obs), bool) if scope is None else (obs[batch].astype(str) == scope).to_numpy()
    d = adata.uns['qc'].get('doublets', {})
    single = sel & (obs['doublet'].astype(str) != 'doublet').to_numpy()
    n, reads, mg, mt = stats(obs.loc[single], metrics)
    rows.append(['Doublets', f'{methods_text(d)} within each {d.get("unit") or batch}; a nucleus '
                 'is a doublet if either method calls it', 'default settings', before, n,
                 None if before is None else before - n, reads, mg, mt])
    before = n
    if 'qc_first_fail' in obs:
        first = obs['qc_first_fail'].astype(str).to_numpy()
        keep = single.copy()
        for r in tested:
            keep &= first != r
            n, reads, mg, mt = stats(obs.loc[keep], metrics)
            rows.append([f'Outliers: {RULE_LABEL[r]}', 'Per QC cluster, on singlets', rule_text(r, settings),
                         before, n, before - n, reads, mg, mt])
            before = n
        if ambient:
            lab = obs['qc_ambient'].fillna(False).astype(bool).to_numpy() & keep
            rows.append(['Ambient label (label)', 'Labels the passing nuclei of QC clusters with mostly ambient RNA; '
                         'removes none', f'cluster median {ambient["column"]} > {ambient["max_median"]:g}; '
                         f'{int(lab.sum()):,} nuclei labelled', n, n, 0, reads, mg, mt])
    return rows


def main():
    args = build_parser().parse_args()
    metrics = {k: v for k, v in json.loads(args.metrics).items() if v}
    adata = ad.read_h5ad(args.adata)
    obs = report_obs(adata, metrics)
    U = adata.uns['qc']
    batch = args.batch
    map_key = f'X_{U["projection"]}_qc'
    emb = adata.obsm[map_key]
    resolutions = [f'cluster_qc_res{float(r):g}' for r in np.atleast_1d(U['resolutions'])]
    clusters = 'cluster_qc'
    take = qc._sample(obs[clusters], args.max_cells)
    cl_colour = qc._cat(obs[clusters].iloc[take], adata.uns.get(f'{clusters}_colors'))

    # --- outliers (when the stage ran)
    outl, tested, settings, ambient, fate_take = None, [], {}, None, None
    if 'outliers' in adata.uns:
        rec = adata.uns['outliers']
        settings = dict(rec['settings'])
        limits = rec['limits'] if isinstance(rec['limits'], pd.DataFrame) else pd.DataFrame(rec['limits'])
        th, flags, tested = outlier_tables(obs, settings, limits)
        if 'ambient' in rec:
            a = rec['ambient']
            col = a['column']
            passed = obs['qc_pass'].astype(bool)
            med = obs.loc[passed, col].groupby(obs.loc[passed, clusters].astype(str)).median()
            ambient = {'column': col, 'max_median': float(a['max_median']),
                       'medians': {c: qc._num(v) for c, v in med.items()},
                       'flagged': [str(c) for c in np.atleast_1d(a['clusters'])],
                       'n': int(a['nuclei_passing'])}
        outl = qc.outliers(obs, clusters, th, flags, group=batch, emb=emb, ambient=ambient)
        outl['rule_rows'] = [f'{RULE_LABEL[r]}: {rule_text(r, settings)}' for r in tested]
        # what happened to each nucleus on the maps: doublet, kept, or the first rule that removed it
        first = obs['qc_first_fail'].astype(str).to_numpy()
        fate = np.where(obs['qc_pass'].astype(bool), 'kept', 'doublet').astype(object)
        for r in tested:
            fate[first == r] = f'removed: {RULE_LABEL[r]}'
        cats = ['kept', 'doublet'] + [f'removed: {RULE_LABEL[r]}' for r in tested]
        fate_take = {'codes': pd.Categorical(fate[take], categories=cats).codes.tolist(), 'categories': cats,
                     'colours': [FATE_COLOUR[c] for c in cats]}

    # --- steps: all nuclei and each batch
    batches = sorted(obs[batch].astype(str).unique())
    steps_all = {'all': step_rows(adata, obs, batch, metrics, tested, settings, ambient),
                 **{b: step_rows(adata, obs, batch, metrics, tested, settings, ambient, b) for b in batches}}
    steps = [{'step': r[0], 'n_out': r[4], 'reads': r[6]} for r in steps_all['all']]

    # --- CellBender (when it ran)
    cellbender = None
    CB = adata.uns.get('cellbender')
    if CB is not None:
        b = CB['batches'].set_index('batch')
        b.index = b.index.astype(str)
        fate_b = pd.DataFrame({'called': b['called']})
        if 'qc_pass' in obs:
            g = obs.groupby(obs[batch].astype(str), observed=True)
            fate_b['kept'] = g['qc_pass'].sum()
        metrics_cb = CB['metrics'].set_index('batch') if 'metrics' in CB else pd.DataFrame(index=b.index)
        metrics_cb = metrics_cb.apply(pd.to_numeric, errors='coerce')
        extra = None
        if 'background_fraction' in obs:
            extra = pd.DataFrame({'median ambient share': obs.groupby(obs[batch].astype(str),
                                                                      observed=True)['background_fraction'].median()})
        cellbender = qc.cellbender(CB['knee'], json.loads(CB['curves']), metrics_cb, fate_b.fillna(0).astype(int),
                                   extra)
        cellbender['min_probability'] = float(CB['min_probability'])

    # --- doublets
    calls = [c for c in ('doublet_scdblfinder', 'doublet_vaeda') if c in obs]
    dbl = qc.doublets(obs, calls, batch, args.well, emb, take)
    dbl['rule'] = 'either'

    # --- TopOMetry and clusters
    embeds = {m: adata.obsm[f'X_{m}_qc'] for m in np.atleast_1d(U['maps']) if f'X_{m}_qc' in adata.obsm}
    local = U.get('local_id') or None
    topo = qc.topometry(U.get('evaluation'), json.loads(U.get('global_id', '{}')),
                        obs[local] if local and local in obs else None, embeds, take, cl_colour, removed=fate_take)
    topo.update(basis=U['basis'], projection=U['projection'])
    eig = json.loads(U.get('eigen', '{}'))
    key = eig.get('_settings', {}).get('current_eigenbasis')
    if key in eig:
        topo['eigen'] = {'name': key, **eig[key], 'knn': eig['_settings'].get('base_knn')}
    colour_by = {f'QC cluster (res {float(U["resolution"]):g})': cl_colour,
                 batch: qc._cat(obs[batch].iloc[take], adata.uns.get(f'{batch}_colors')),
                 args.sample: qc._cat(obs[args.sample].iloc[take], adata.uns.get(f'{args.sample}_colors'))}
    for c in [c for c in args.colour_by.split(',') if c and c in obs]:
        colour_by[c] = qc._cat(obs[c].iloc[take], adata.uns.get(f'{c}_colors'))
    clus = qc.clusters(obs, resolutions, emb, take, colour_by)
    clus['chosen'] = f'cluster_qc_res{float(U["resolution"]):g}'

    # --- header, methods, provenance
    n_in = steps_all['all'][0][4]
    n_dbl = int((obs['doublet'].astype(str) == 'doublet').sum())
    facts = [[f'{n_in:,}', 'nuclei in' + (' (called by CellBender)' if CB is not None else '')],
             [f'{n_dbl:,}', 'doublets']]
    if outl is not None:
        n_pass = int(obs['qc_pass'].sum())
        facts += [[f'{len(obs) - n_pass - n_dbl:,}', 'other outliers'], [f'{n_pass:,}', 'nuclei pass']]
        if ambient:
            facts.append([f'{ambient["n"]:,}', 'pass, ambient label'])
    facts += [[str(obs[clusters].nunique()), 'QC clusters'], [str(len(batches)), f'{batch} groups']]
    payload = {
        'subtitle': [f'{len(obs):,} nuclei in {len(batches)} {batch} groups',
                     'Hover for values, drag to zoom, double-click to reset'],
        'labels': {'batch': batch, 'unit': args.well or (U.get('doublets', {}).get('unit') or batch),
                   'map': U['projection']},
        'facts': facts, 'steps': steps, 'steps_all': steps_all, 'cellbender': cellbender, 'doublets': dbl,
        'outliers': outl, 'topometry': topo, 'clusters': clus, 'diverging': True,
        'methods': methods(adata, batch, settings, tested, ambient),
    }
    versions = {**dict(U.get('versions', {})), **dict(U.get('doublets', {}).get('versions', {}))}
    if CB is not None:
        versions['cellbender'] = CB.get('version', '')
    record = {'command': args.command or ' '.join(sys.argv),
              'settings': {'outliers': settings, 'topometry': dict(U.get('settings', {})),
                           'minimal filter': dict(U.get('minimal_filter', {})), 'nuclei on maps': len(take)},
              'versions': {'pipeline': args.version, 'anndata': version('anndata'), 'pandas': pd.__version__,
                           **{k: str(v) for k, v in versions.items()}},
              'inputs': {'AnnData': {'path': Path(args.adata).name, 'nuclei': len(obs), 'genes': adata.n_vars}},
              'date': datetime.datetime.now().strftime('%Y-%m-%d %H:%M')}
    tools = {'Scanpy': (versions.get('scanpy'), 'used'), 'anndata': (version('anndata'), 'used'),
             'TopOMetry': (versions.get('topometry'), 'used'), 'Leiden': (None, 'used'), 'igraph': (None, 'used')}
    if CB is not None:
        tools = {'CellBender': (CB.get('version'), 'used'), **tools}
    for m, name in (('scdblfinder', 'scDblFinder'), ('vaeda', 'vaeda')):
        if m in U.get('doublets', {}).get('methods', []):
            tools[name] = (versions.get(m), 'used')
    if outl is not None:
        tools['MAD outlier rule'] = (None, 'emulated')
    tools['clustree'] = (None, 'emulated')
    html = render_page('qc_report.html.j2', 'qc_report.js', payload, 'QC report', record, cite(tools))
    Path(args.out).write_text(html, encoding='utf-8')
    log.info(f'{args.out}: {len(html) / 1e6:.1f} MB')


def methods(adata: ad.AnnData, batch: str, settings: dict, tested: list, ambient) -> list:
    """The Methods tab: one block per step, one fact per bullet."""
    U = adata.uns['qc']
    out = []
    CB = adata.uns.get('cellbender')
    if CB is not None:
        out.append(['CellBender', [f'CellBender {CB.get("version", "")} remove-background, one run per {batch}.',
                                   f'Nuclei kept: cell probability > {CB["min_probability"]:g}. The counts stay raw.']])
    mf = U.get('minimal_filter', {})
    sets = dict(U.get('gene_sets', {}))
    listed = ', '.join(f'{k} ({v} genes)' for k, v in sets.items())
    out.append(['QC metrics', [f'Species: {U.get("species", "")}. Each metric is the % of a nucleus\'s counts in a '
                               f'gene set of the species file: {listed}.',
                               f'Minimal filter: genes ≥ {mf.get("min_genes")} per nucleus, then genes in ≥ '
                               f'{mf.get("min_cells")} nuclei.']])
    d = U.get('doublets', {})
    out.append(['Doublets', [f'{methods_text(d)}, run within each {d.get("unit") or batch}.',
                             'A nucleus is a doublet if either method calls it.']])
    out.append(['TopOMetry', [f'Basis: {U["basis"]}. Map: {U["projection"]}. Scores: PF1, PJS, SP (TopOMetry).',
                              f'QC clusters: Leiden ({U.get("leiden", "")}) on the basis graph, resolution '
                              f'{float(U["resolution"]):g}.']])
    if tested:
        out.append(['Outliers', ['Per QC cluster, on singlets. Limits come from the singlets of each cluster and '
                                 'apply to all its nuclei. A nucleus that fails any rule does not pass.',
                                 f'Clusters with fewer than {settings.get("min_nuclei")} singlets are not tested.'],
                    [['metric', 'rule'], [[RULE_LABEL[r], rule_text(r, settings)] for r in tested]]])
    if ambient:
        out.append(['Ambient label', [f'Ambient share: {ambient["column"]}, the share of a nucleus\'s counts that '
                                      'CellBender estimates to be ambient RNA.',
                                      f'A QC cluster is labelled if the median ambient share of its passing nuclei is '
                                      f'above {ambient["max_median"]:g}. No nucleus is removed by this label.']])
    out.append(['Limits', ['Local eccentricity is computed for this report from each map (30 nearest neighbours on '
                           'the map).']])
    return out


if __name__ == '__main__':
    handler = logging.StreamHandler()
    handler.setFormatter(logging.Formatter('{asctime} {levelname} {message}', style='{'))
    logging.basicConfig(level=logging.INFO, handlers=[handler])
    main()
