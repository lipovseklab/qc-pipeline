#!/usr/bin/env python3
"""The QC report: one self-contained HTML page from the AnnData the outliers stage writes. Tabs: Steps, CellBender
(when the cellbender stage ran), Doublets, Outliers, TopOMetry, Clusters, Methods, Provenance.

The script reads everything from the AnnData:
- the step records: uns['qc']['steps']
- CellBender's tables: uns['cellbender']
- the doublet calls: obs doublet*, uns['doublets']
- the outlier labels and limits: obs qc_<rule> and qc_first_fail, uns['outliers']
- TopOMetry's choices and scores: uns['qc']
The page calls the batch column "batch" (the subtitle names the obs column) and shows the run's other column names.
reports/qc_page.py builds the payload parts and holds the label and colour of
each outlier rule.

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

from core.log import setup_logging
from reports import qc_page
from reports.references import cite, inside, plotting
from reports.report import input_file, render_page, safe_command

log = logging.getLogger('qc_report')

METHOD_NAME = {'scdblfinder': 'scDblFinder', 'vaeda': 'vaeda'}     # doublet methods as their authors write them


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--adata', required=True, help='AnnData from the outliers stage')
    p.add_argument('--batch', required=True, help='obs column of the processing batch (e.g. plate)')
    p.add_argument('--sample', required=True, help='obs column of the sample')
    p.add_argument('--metrics', required=True,
                   help='JSON {reads, transcripts, genes}: the obs columns of the per-nucleus metrics')
    p.add_argument('--well', default='', help='obs column drawn as a grid of doublet rates (e.g. a well); optional')
    p.add_argument('--colour-by', default='', help='more obs columns to colour the cluster maps by, comma-separated')
    p.add_argument('--max-cells', type=int, default=30000, help='nuclei drawn on maps (a sample; display limit)')
    p.add_argument('--version', default='', help='pipeline version, for Provenance')
    p.add_argument('--command', default='', help='the pipeline command line, shown in Provenance')
    p.add_argument('--out', default='qc_report.html')
    return p


def methods_text(doublets: dict) -> str:
    """The doublet methods that ran, by name ('scDblFinder and vaeda')."""
    return ' and '.join(METHOD_NAME.get(m, m) for m in doublets.get('methods', []))


def doublet_rule(doublets: dict, batch: str, column: str) -> str:
    """How the outlier rule's doublets were called, in words: the doublets stage's call, or another obs column."""
    if column != 'doublet':
        return f'The calls in the obs column {column} (outliers_doublet_column)'
    unit = doublets.get('unit') or batch
    text = f'{methods_text(doublets)} within each {"batch" if unit == batch else unit}'
    if len(doublets.get('methods', [])) > 1:
        text += '; a nucleus is a doublet if either method calls it'
    return text


def label(rule: str) -> str:
    return qc_page.RULE_STYLE[rule][0]


def rule_text(rule: str, s: dict) -> str:
    """One outlier rule in words, from the settings it ran with."""
    scale = f'{s["transform"]}(value)' if s.get('transform') not in (None, '', 'none') else 'the value'
    return {'reads': f'outside median ± {s["nmads"]:g} MADs of {scale}',
            'genes': f'outside median ± {s["nmads"]:g} MADs of {scale}, from the nuclei that pass the reads rules',
            'reads_max': f'above {s["reads_max"]:,.0f}',
            'mito': f'above {s["mito_max"]:g}%',
            'rrna': f'above {s["rrna_max"]:g}% (nuclear rRNA genes, see Methods)'}[rule]


def rules_run(obs: pd.DataFrame) -> list:
    """The outlier rules that tested at least one nucleus, in rule order (the doublet rule aside)."""
    return [r for r in qc_page.RULE_STYLE if f'qc_{r}' in obs and (obs[f'qc_{r}'] != 'not tested').any()]


def plotted_metrics(metrics: dict, rules: list, settings: dict, limits: pd.DataFrame) -> list:
    """The metrics the Outliers tab plots, with each cluster's limits where a rule reads the metric. The drawn upper
    limit of reads is the lower of its MAD limit and the reads cap; the cap alone where a cluster has no MAD limit."""
    th = limits.assign(cluster=limits['cluster'].astype(str)).set_index('cluster')
    cap = settings.get('reads_max') or np.inf

    def per_cluster(lo, hi):
        return {c: [lo[c] if lo is not None else None, hi[c] if hi is not None else None] for c in th.index}
    out = []
    if metrics.get('reads') and ('reads' in rules or 'reads_max' in rules):
        out.append({'column': metrics['reads'], 'label': 'reads', 'log': True,         # fmin: NaN gives the cap
                    'limits': per_cluster(th['reads_low'], np.fmin(th['reads_high'], cap))})
    out.append({'column': metrics['genes'], 'label': 'genes', 'log': True,
                'limits': per_cluster(th['genes_low'], th['genes_high'])})
    if metrics.get('transcripts') and metrics['transcripts'] not in [m['column'] for m in out]:
        out.append({'column': metrics['transcripts'], 'label': 'transcripts', 'log': True, 'limits': None})
    if 'mito' in rules:
        out.append({'column': 'pct_mito', 'label': label('mito'), 'log': False,
                    'limits': per_cluster(None, pd.Series(settings['mito_max'], index=th.index))})
    if 'rrna' in rules:
        out.append({'column': 'pct_rrna', 'label': label('rrna'), 'log': False,
                    'limits': per_cluster(None, pd.Series(settings['rrna_max'], index=th.index))})
    return out


def stats(o: pd.DataFrame, metrics: dict) -> tuple:
    """nuclei, reads, median genes, median transcripts of the nuclei in `o`."""
    reads = int(o[metrics['reads']].sum()) if metrics.get('reads') else None
    med = lambda m: float(o[metrics[m]].median()) if metrics.get(m) and len(o) else None   # noqa: E731
    return len(o), reads, med('genes'), med('transcripts')


def step_rows(adata: ad.AnnData, batch: str, metrics: dict, rules: list, settings: dict, ambient, scope=None) -> list:
    """The Steps table for all nuclei (scope None) or one batch: [step, what, settings, in, out, removed, reads,
    median genes, median transcripts]. The first rows come from the records the stages wrote; the rest are counted
    from the labels. Outlier rows chain: a nucleus counts under the first rule it fails."""
    obs = adata.obs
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
        if st is None and before is None:            # the batch is not in the data yet
            continue
        if st is None:                               # a step removed every nucleus of the batch: a row of 0
            st = {'nuclei': 0, 'reads': 0 if metrics.get('reads') else None, 'median_genes': None,
                  'median_transcripts': None}
        w, s = what.get(rec['step'], ('The input AnnData', ''))
        n = st['nuclei']
        rows.append([rec['step'], w, s, before, n, None if before is None else before - n, st['reads'],
                     st['median_genes'], st['median_transcripts']])
        before = n
    sel = np.ones(len(obs), bool) if scope is None else (obs[batch].astype(str) == scope).to_numpy()
    d = adata.uns.get('doublets', {})
    keep = sel & (obs['qc_doublet'] != 'fail').to_numpy()
    n, reads, mg, mt = stats(obs.loc[keep], metrics)
    column = settings.get('doublet_column', 'doublet')
    rows.append(['Doublets', doublet_rule(d, batch, column), 'default settings' if column == 'doublet' else '',
                 before, n,
                 None if before is None else before - n, reads, mg, mt])
    before = n
    first = obs['qc_first_fail'].astype(str).to_numpy()
    for r in rules:
        keep &= first != r
        n, reads, mg, mt = stats(obs.loc[keep], metrics)
        rows.append([f'Outliers: {label(r)}', 'Per QC cluster, on singlets', rule_text(r, settings),
                     before, n, before - n, reads, mg, mt])
        before = n
    if ambient:
        labelled = obs['qc_ambient'].fillna(False).astype(bool).to_numpy() & keep
        rows.append(['Ambient RNA flag (flag only)', 'Flags the passing nuclei of QC clusters with mostly ambient RNA; '
                     'removes none', f'cluster median {ambient["column"]} > {ambient["max_median"]:g}; '
                     f'{int(labelled.sum()):,} nuclei flagged', n, n, 0, reads, mg, mt])
    return rows


def ambient_summary(obs: pd.DataFrame, clusters: str, record: dict):
    """The ambient RNA flag for the report: the rule, each cluster's median over its passing nuclei, the labelled
    clusters and nuclei. None when the run had no ambient estimate."""
    if 'ambient' not in record:
        return None
    a = record['ambient']
    passed = obs['qc_pass'].astype(bool)
    med = obs.loc[passed, a['column']].groupby(obs.loc[passed, clusters].astype(str)).median()
    return {'column': a['column'], 'max_median': float(a['max_median']),
            'medians': {c: qc_page._num(v) for c, v in med.items()},
            'flagged': [str(c) for c in np.atleast_1d(a['clusters'])], 'n': int(a['nuclei_passing'])}


def fate_colours(obs: pd.DataFrame, rules: list, take: np.ndarray) -> dict:
    """What happened to each sampled nucleus, for colouring the maps: kept, doublet, or the first rule that removed it
    (colours of reports.qc_page.RULE_STYLE)."""
    first = obs['qc_first_fail'].astype(str).to_numpy()
    fate = np.where(obs['qc_pass'].astype(bool), 'kept', 'doublet').astype(object)
    for r in rules:
        fate[first == r] = f'removed: {label(r)}'
    cats = ['kept', 'doublet'] + [f'removed: {label(r)}' for r in rules]
    colours = [qc_page.KEPT_COLOUR, qc_page.DOUBLET_COLOUR] + [qc_page.RULE_STYLE[r][1] for r in rules]
    return {'codes': pd.Categorical(fate[take], categories=cats).codes.tolist(), 'categories': cats,
            'colours': colours}


def colour_labels(batch: str, sample: str, extra: str, obs, taken: list) -> list:
    """[(label, obs column)] of the Clusters tab's colour list: the batch column as 'batch', the sample, and the
    --colour-by columns, each once. An obs column named 'batch' becomes 'batch (obs)'; a label already taken gets
    ' (obs)' again, so two columns never share a label."""
    out, used = [], set(taken)
    for c in dict.fromkeys([batch, sample] + [c for c in extra.split(',') if c and c in obs]):
        if not c:
            continue
        name = 'batch' if c == batch else f'{c} (obs)' if c == 'batch' else c
        while name in used:
            name = f'{name} (obs)'
        used.add(name)
        out.append((name, c))
    return out


def main():
    args = build_parser().parse_args()
    metrics = {k: v for k, v in json.loads(args.metrics).items() if v}
    adata = ad.read_h5ad(args.adata)
    if 'qc' not in adata.uns:
        # an AnnData from elsewhere, started at outliers: no records of the QC steps to report
        log.warning("no uns['qc'] (the qc stage did not make this AnnData): no QC report")
        return
    # the outlier rule's own record names the clusters it used; qc_doublet holds its doublet calls
    record = adata.uns['outliers']
    settings = dict(record['settings'])
    obs, U, batch, clusters = adata.obs, adata.uns['qc'], args.batch, settings['clusters']
    emb = adata.obsm[f'X_{U["projection"]}_qc']
    take = qc_page._sample(obs['cluster_qc'], args.max_cells)        # the QC clusters and map, from the qc stage
    cl_colour = qc_page._cat(obs['cluster_qc'].iloc[take], adata.uns.get('cluster_qc_colors'))

    # --- outliers
    limits = record['limits'] if isinstance(record['limits'], pd.DataFrame) else pd.DataFrame(record['limits'])
    rules = rules_run(obs)
    ambient = ambient_summary(obs, clusters, record)
    outl = qc_page.outliers(obs, clusters, rules, plotted_metrics(metrics, rules, settings, limits), group=batch,
                            emb=emb, ambient=ambient)

    # --- steps: all nuclei and each batch
    # every batch of the step records too: a batch the minimal filter emptied is not in obs
    recorded = {b for rec in json.loads(adata.uns['qc']['steps']) for b in rec['batches']}
    batches = sorted(set(obs[batch].astype(str)) | recorded)
    # all nuclei apart from the batches: a batch may itself be named 'all'
    step_table = {'all': step_rows(adata, batch, metrics, rules, settings, ambient),
                  'batches': {b: step_rows(adata, batch, metrics, rules, settings, ambient, b) for b in batches}}
    steps = [{'step': r[0], 'n_out': r[4], 'reads': r[6]} for r in step_table['all']]

    # --- CellBender (when it ran)
    cellbender = None
    CB = adata.uns.get('cellbender')
    if CB is not None:
        b = CB['batches'].set_index('batch')
        by_batch = obs.groupby(obs[batch].astype(str), observed=True)
        # what happens to the nuclei CellBender called, per batch; the parts add up to 'called'
        is_doublet = (obs['qc_doublet'] == 'fail').groupby(obs[batch].astype(str), observed=True)
        fate_b = pd.DataFrame({'called': b['called'].set_axis(b.index.astype(str)), 'kept': by_batch['qc_pass'].sum(),
                               'doublets': is_doublet.sum(), 'nuclei': by_batch.size()}).fillna(0)
        fate_b['outliers'] = fate_b['nuclei'] - fate_b['kept'] - fate_b['doublets']
        fate_b['minimal filter'] = fate_b['called'] - fate_b['nuclei']
        fate_b = fate_b.drop(columns='nuclei')
        metrics_cb = CB['metrics'].set_index('batch') if 'metrics' in CB else pd.DataFrame(index=fate_b.index)
        extra = (pd.DataFrame({'median ambient share': by_batch['background_fraction'].median()})
                 if 'background_fraction' in obs else None)
        metrics_cb = metrics_cb.apply(pd.to_numeric, errors='coerce')
        cellbender = qc_page.cellbender(CB['knee'], json.loads(CB['curves']), metrics_cb, fate_b.astype(int), extra)
        cellbender['min_probability'] = float(CB['min_probability'])

    # --- doublets
    calls = [c for c in ('doublet_scdblfinder', 'doublet_vaeda') if c in obs]
    shown = [(metrics[k], k) for k in ('genes', 'transcripts', 'reads') if metrics.get(k)]
    # the grid unit: --well (report_well, else doublets_unit), else the unit the doublets stage saved (a restart at
    # outliers has no setting); the calls themselves were made within the saved unit (the batch when none)
    called_in = str(adata.uns.get('doublets', {}).get('unit') or '') or batch
    unit = args.well or (called_in if called_in != batch else '')
    well = unit if unit != batch else ''
    if well and well not in obs:
        log.warning(f"obs has no {well!r} column (report_well): no grid of doublet rates")
    dbl = qc_page.doublets(obs, calls, batch, well, emb, take, shown)

    # --- damage panel: shown only (qc_filter.py computes it; no rule reads it); none in an older AnnData
    damage = qc_page.damage_panel(adata.obsm.get('qc_damage_panel'), dict(U.get('damage_panel', {})), take,
                                  obs[clusters] if clusters in obs else None)

    # --- TopOMetry and clusters
    embeds = {m: adata.obsm[f'X_{m}_qc'] for m in np.atleast_1d(U['maps']) if f'X_{m}_qc' in adata.obsm}
    local = U.get('local_id') or None
    topo = qc_page.topometry(U.get('evaluation'), json.loads(U.get('global_id', '{}')),
                        obs[local] if local and local in obs else None, embeds, take, cl_colour,
                        removed=fate_colours(obs, rules, take))
    topo.update(basis=U['basis'], projection=U['projection'], basis_setting=U.get('basis_setting', 'auto'),
                basis_rule=U.get('basis_rule', ''))
    topo.update(qc_page.eigen(U.get('eigen')))
    resolution = f'{float(U["resolution"]):g}'
    colour_by = {f'QC cluster (res {resolution})': cl_colour}
    for name, c in colour_labels(batch, args.sample, args.colour_by, obs, list(colour_by)):
        colour_by[name] = qc_page._cat(obs[c].iloc[take], adata.uns.get(f'{c}_colors'))
    resolutions = [f'cluster_qc_res{float(r):g}' for r in np.atleast_1d(U['resolutions'])]
    clus = qc_page.clusters(obs, resolutions, emb, take, colour_by)
    clus['chosen'] = f'cluster_qc_res{resolution}'

    # --- header, methods, provenance
    n_dbl = int((obs['qc_doublet'] == 'fail').sum())
    n_pass = int(obs['qc_pass'].sum())
    facts = [[f'{step_table["all"][0][4]:,}', 'nuclei in' + (' (called by CellBender)' if CB is not None else '')],
             [f'{n_dbl:,}', 'doublets'], [f'{len(obs) - n_pass - n_dbl:,}', 'other outliers'],
             [f'{n_pass:,}', 'nuclei pass']]
    if ambient:
        facts.append([f'{ambient["n"]:,}', 'pass, with ambient RNA flag'])
    facts += [[str(obs['cluster_qc'].nunique()), 'QC clusters']]
    if clusters != 'cluster_qc':                     # the outlier limits were set per other groups
        facts += [[str(obs[clusters].nunique()), f'{clusters} groups (outlier limits)']]
    facts += [[str(len(batches)), 'batches']]
    payload = {
        'subtitle': [f'{len(obs):,} nuclei in {len(batches)} batches (obs column {batch})',
                     'Hover for values, drag to zoom, double-click to reset'],
        'labels': {'batch': 'batch', 'unit': unit or 'batch', 'called_in': 'batch' if called_in == batch else called_in,
                   'map': U['projection']},
        'facts': facts, 'steps': steps, 'step_table': step_table, 'cellbender': cellbender, 'doublets': dbl,
        'outliers': outl, 'damage': damage, 'topometry': topo, 'clusters': clus,
        'methods': methods(adata, batch, settings, rules, ambient, topo['k_ecc']),
    }
    versions = {**dict(U.get('versions', {})), **dict(adata.uns.get('doublets', {}).get('versions', {}))}
    if CB is not None:
        versions['cellbender'] = CB.get('version', '')
    dbl_settings = {k: v for k, v in adata.uns.get('doublets', {}).items() if k in ('methods', 'unit', 'rate')}
    run = {'command': safe_command(sys.argv), 'pipeline_command': args.command,
           'settings': flat({'minimal filter': dict(U.get('minimal_filter', {})),
                             'topometry': dict(U.get('settings', {})), 'doublets': dbl_settings,
                             'outliers': settings, 'report': {'nuclei on maps': len(take)}}),
           'versions': {'pipeline': args.version, 'anndata': version('anndata'), 'pandas': pd.__version__,
                        **{k: str(v) for k, v in versions.items()}},
           'inputs': {'AnnData': input_file(args.adata, nuclei=len(obs), genes=adata.n_vars)},
           'date': datetime.datetime.now().strftime('%Y-%m-%d %H:%M')}
    tools = {'CellBender': (versions.get('cellbender'), 'used')} if CB is not None else {}
    tools.update({'Scanpy': (versions.get('scanpy'), 'used'), 'anndata': (version('anndata'), 'used'),
                  'TopOMetry': (versions.get('topometry'), 'used'), 'hnswlib': (versions.get('hnswlib'), 'used'),
                  'igraph': (versions.get('igraph'), 'used'),
                  # Leiden: the leidenalg package, or igraph's own implementation (the qc_leiden setting)
                  'Leiden': (versions.get('leidenalg') if U.get('leiden') == 'leidenalg'
                             else inside('igraph', versions.get('igraph')), 'used')})
    if any('PaCMAP' in str(m) for m in np.atleast_1d(U['maps'])):      # a PaCMAP map was made (qc_projections)
        tools['PaCMAP'] = (versions.get('pacmap'), 'used')
    for m in adata.uns.get('doublets', {}).get('methods', []):
        tools[METHOD_NAME.get(m, m)] = (versions.get(m), 'used')
    # the papers behind the damage-panel genes the tab shows (role 'data': the species file names the genes)
    panel_genes = {g.upper() for g in damage['genes']} if damage else set()
    tools.update({f'damage panel: {g}': (None, 'data') for g in ('MALAT1', 'CDK8') if g in panel_genes})
    tools.update({'MAD outlier rule': (None, 'emulated'), 'clustree': (None, 'emulated'), **plotting()})
    html = render_page('qc_report.html.j2', 'qc_report.js', payload, 'QC report', run, cite(tools))
    Path(args.out).write_text(html, encoding='utf-8')
    log.info(f'{args.out}: {len(html) / 1e6:.1f} MB')


def flat(d: dict, prefix: str = '') -> dict:
    """Nested settings as one level, 'group.name': value, so the Provenance tab lists each setting on its own row."""
    out = {}
    for k, v in d.items():
        name = f'{prefix}.{k}' if prefix else str(k)
        if isinstance(v, dict):
            out.update(flat(v, name))
        else:
            out[name] = ', '.join(map(str, v)) if isinstance(v, (list, tuple, np.ndarray)) else v
    return out


def cellbender_methods(CB: dict) -> list:
    """How CellBender ran, in words, from uns['cellbender']['run'] (an older record has no run: the version only)."""
    run = dict(CB.get('run', {}))
    name = f'CellBender {CB.get("version", "")} remove-background'
    if run.get('source') == 'files':
        first = (f'{name}, run outside the pipeline (cellbender_h5): the stage read its cell calls and ambient '
                 'estimates.')
    elif run.get('source') == 'run':
        expected = ('from the cellbender CSV, per batch (CellBender\'s own estimates where a value is blank)'
                    if run.get('expected') == 'csv' else 'CellBender\'s own estimates')
        parts = [f'fpr {run["fpr"]:g}' if 'fpr' in run else '', f'{run["epochs"]} epochs' if 'epochs' in run else '',
                 f'learning rate {run["learning_rate"]:g}' if 'learning_rate' in run else '']
        settings = ', '.join(p for p in parts if p)
        first = (f'{name}, one run per batch{": " + settings if settings else ""}. Expected cells and droplets: '
                 f'{expected}.')
    else:
        first = f'{name}.'
    return [first, f'Nuclei kept: cell probability > {CB["min_probability"]:g}. The counts stay raw.']


def doublet_rate(doublets: dict, column: str) -> list:
    """scDblFinder's expected doublet rate, when it ran and its call is the rule's (empty: its own estimate)."""
    if column != 'doublet' or 'scdblfinder' not in doublets.get('methods', []):
        return []
    rate = str(doublets.get('rate', '') or '') or "scDblFinder's own estimate"
    return [f'Expected doublet rate (scDblFinder, doublets_rate): {rate}.']


def basis_methods(U: dict) -> str:
    """How the basis was chosen: the qc_basis setting and, with auto, the rule in the record."""
    setting = U.get('basis_setting')
    if setting is None:
        return 'How the basis was chosen is not recorded (an older run).'
    if setting != 'auto':
        return f'Basis set with qc_basis: {setting}, with its best map.'
    if U.get('basis_rule'):
        return ('Basis and map chosen with qc_basis auto: each map is paired with the basis it is made from, a pair '
                'scores the mean of the two mean scores (mean of PF1, PJS and SP), and the best pair wins.')
    return 'Basis chosen with qc_basis auto. The record of this run does not name the rule (an older run).'


def methods(adata: ad.AnnData, batch: str, settings: dict, rules: list, ambient, k_ecc: int) -> list:
    """The Methods tab: one block per step, one fact per bullet."""
    U = adata.uns['qc']
    out = []
    CB = adata.uns.get('cellbender')
    if CB is not None:
        out.append(['CellBender', cellbender_methods(CB)])
    mf = U.get('minimal_filter', {})
    listed = ', '.join(f'{k} ({v} gene{"" if v == 1 else "s"})' for k, v in dict(U.get('gene_sets', {})).items())
    out.append(['QC metrics', [f'Species: {U.get("species", "")}. Each metric is the % of a nucleus\'s counts in a '
                               f'gene set of the species file: {listed}.',
                               f'Minimal filter: genes ≥ {mf.get("min_genes")} per nucleus, then genes in ≥ '
                               f'{mf.get("min_cells")} nuclei.']])
    d = adata.uns.get('doublets', {})
    column = settings.get('doublet_column', 'doublet')
    out.append(['Doublets', [doublet_rule(d, batch, column) + '.'] + doublet_rate(d, column)])
    out.append(['TopOMetry', [f'Basis: {U["basis"]}. Map: {U["projection"]}. Scores: PF1, PJS, SP (TopOMetry).',
                              basis_methods(U),
                              f'QC clusters: Leiden ({U.get("leiden", "")}) on the basis graph, resolution '
                              f'{float(U["resolution"]):g}.']])
    clusters = settings.get('clusters', 'cluster_qc')
    out.append(['Outliers', [f'Per cluster of {clusters} (outliers_clusters), on singlets. '
                             'Limits come from the singlets of each cluster and apply to all its nuclei. A nucleus '
                             'that fails any rule does not pass.',
                             f'reads: not tested in a cluster with fewer than {settings.get("min_nuclei")} singlets. '
                             f'genes: not tested when fewer than {settings.get("min_nuclei")} singlets are left after '
                             'the reads rule and the reads cap. The caps and the other rules still apply.'],
                [['metric', 'rule'], [[label(r), rule_text(r, settings)] for r in rules]]])
    if ambient:
        out.append(['Ambient RNA flag', [f'Ambient share: {ambient["column"]}, the share of a nucleus\'s counts that '
                                         'CellBender estimates to be ambient RNA.',
                                         f'A QC cluster is flagged if the median ambient share of its passing nuclei '
                                         f'is above {ambient["max_median"]:g}. The flag removes no nucleus.']])
    panel = dict(U.get('damage_panel', {}))
    if panel and 'qc_damage_panel' in adata.obsm:
        out.append(['Damage panel', [f'Each gene\'s share of the nucleus\'s counts (%), for the species file\'s '
                                     f'damage panel: {", ".join(panel)}. Shown only: no rule reads it.']])
    out.append(['Limits', [f'Local eccentricity is computed for this report from each map ({k_ecc} nearest neighbours '
                           'on the map).']])
    return out


if __name__ == '__main__':
    setup_logging()
    main()
