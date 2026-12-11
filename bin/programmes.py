#!/usr/bin/env python3
"""Programmes stage: cNMF gene expression programmes (GEPs) of one scope (the whole data, or a subset), in three steps
around cNMF's own factorize.

  prepare    the scope's raw counts and cNMF genes (the clusters stage's HVGs, or a given list); the k grid (the
             number of clusters rounded up to --k-step, then --k-steps values); `cnmf prepare` into the folder cnmf/.
  (factorize `cnmf factorize`, one task per worker: modules/local/programmes_factorize)
  consensus  `cnmf combine`; the k rule over the grid and the density threshold of every k (gep_lib.k_rule); the
             chosen k; `cnmf consensus` at that k and its threshold; the reliability of each GEP.
  finish     the scope's AnnData (usage, marker and programme scores, gene scores, the record), the long tables (CSV.gz,
             a subset column in each) and an Excel workbook with one tab per GEP (gep_lib.gep_checks).

cNMF: Kotliar D, Veres A, Nagy MA, et al. (2019). Identifying gene expression programs of cell-type identity and
cellular activity with single-cell RNA-Seq. eLife 8:e43803. doi:10.7554/eLife.43803
"""
import argparse
import json
import logging
import re
import shutil
import sys
from importlib.metadata import version
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))   # bin/ modules, wherever this runs from
from core.contracts import BLANK, key  # noqa: E402
from plain_strings import plain_strings, write_plain  # noqa: E402

log = logging.getLogger('programmes')

NAME = 'cnmf'          # cNMF's run name; each task has its own folder, so one name is enough


def counts_of(adata: ad.AnnData) -> tuple:
    """Raw counts and their genes, from layers['counts'], else .raw, else X (the contract's order)."""
    if 'counts' in adata.layers:
        return adata.layers['counts'], adata.var_names
    if adata.raw is not None:
        return adata.raw.X, adata.raw.var_names
    return adata.X, adata.var_names


def scope_nuclei(path, scope: str) -> ad.AnnData:
    """The scope's nuclei from the AnnData at `path`: those with a cluster label. A clusters-stage AnnData of the scope
    has nothing else; an AnnData a run starts from may hold the whole data, with empty labels outside the scope (as the
    contract allows). Text is made plain strings first: cNMF pairs genes wrongly with nullable string names
    (plain_strings.py)."""
    adata = ad.read_h5ad(path)
    plain_strings(adata)
    labels = adata.obs[key('cluster', scope)]
    keep = ~(labels.isna() | labels.astype(str).str.strip().isin(BLANK)).to_numpy()
    if not keep.any():
        raise SystemExit(f'no nucleus has a {key("cluster", scope)!r} label')
    return adata if keep.all() else adata[keep].copy()


def safe(label) -> str:
    """A cluster label made safe for a column name: 'Tide pool 1' -> 'Tide_pool_1'."""
    return re.sub(r'[^A-Za-z0-9]+', '_', str(label)).strip('_') or 'x'


# ---- prepare ---------------------------------------------------------------------------------------------------
def cmd_prepare(args):
    from cnmf import cNMF
    from gep_lib.k_rule import default_grid
    adata = scope_nuclei(args.adata, args.scope)
    clusters = key('cluster', args.scope)
    n_clusters = int(adata.obs[clusters].nunique())
    ks = sorted(set(args.k)) if args.k else default_grid(n_clusters, args.k_step, args.k_steps)
    if args.selected_k and args.selected_k not in ks:     # stop now, not after every factorisation has run
        raise SystemExit(f'programmes_selected_k {args.selected_k} is not in the k grid {ks}: add it to programmes_k')
    if args.hvgs:
        hvgs = [g.strip() for g in Path(args.hvgs).read_text().splitlines() if g.strip()]
        source = f'gene list {Path(args.hvgs).name}'
    else:
        col = key('highly_variable', args.scope)
        if col not in adata.var:
            raise SystemExit(f'no var[{col!r}] (the clusters stage\'s HVGs): give a gene list with programmes_hvgs')
        hvgs = list(adata.var_names[adata.var[col].astype(bool)])
        source = f'var[{col!r}]'
    X, genes = counts_of(adata)
    X = sp.csr_matrix(X, dtype=np.float32)
    # the counts file keeps the genes detected in the scope, and cNMF needs every one of its genes in that file:
    # a gene list made for other data can name genes with no counts here
    detected = np.asarray((X > 0).sum(0)).ravel() > 0
    usable = set(pd.Index(genes)[detected])
    missing = sorted(set(hvgs) - usable)
    if missing:
        log.warning(f'{len(missing)} cNMF genes have no counts in this scope, left out: {missing[:5]}')
    hvgs = [g for g in hvgs if g in usable]
    if not hvgs:
        raise SystemExit('none of the cNMF genes has counts in this scope')
    # cNMF stops on a nucleus with no counts on its genes; those nuclei get no usage (NaN) and are counted
    on_hvgs = np.asarray(X[:, pd.Index(genes).get_indexer(hvgs)].sum(1)).ravel() > 0
    counts = ad.AnnData(X=X[on_hvgs][:, detected], obs=pd.DataFrame(index=adata.obs_names[on_hvgs]),
                        var=pd.DataFrame(index=pd.Index(genes)[detected]))
    counts.write_h5ad('counts.h5ad')
    Path('genes.txt').write_text('\n'.join(hvgs) + '\n')
    cNMF(output_dir='.', name=NAME).prepare(counts_fn='counts.h5ad', components=ks, n_iter=args.n_iters,
                                            seed=args.seed, genes_file='genes.txt')
    Path('counts.h5ad').unlink()
    grid = {'k': ks, 'grid': 'programmes_k setting' if args.k else
            f'{args.k_steps} values from {n_clusters} clusters rounded up to a step of {args.k_step}',
            'k_step': args.k_step, 'clusters': n_clusters, 'genes': len(hvgs), 'genes_from': source,
            'nuclei': int(on_hvgs.sum()), 'nuclei_without_counts_on_genes': int((~on_hvgs).sum()),
            'n_iters': args.n_iters, 'seed': args.seed}
    Path(NAME, 'grid.json').write_text(json.dumps(grid, indent=1) + '\n')
    log.info(f'k grid {ks}; {len(hvgs):,} genes ({source}); {int(on_hvgs.sum()):,} nuclei '
             f'({int((~on_hvgs).sum())} without counts on these genes, left out)')


# ---- consensus -------------------------------------------------------------------------------------------------
def cmd_consensus(args):
    from cnmf import cNMF
    from gep_lib import k_rule
    run_dir = Path(args.run) / NAME
    grid = json.loads((run_dir / 'grid.json').read_text())
    ks = grid['k']
    cnmf = cNMF(output_dir=args.run, name=NAME)
    cnmf.combine(components=ks)
    res = k_rule.grid(run_dir, NAME, ks, args.r, args.rule_threshold, args.cosine, args.n_init)
    chosen = k_rule.choose(res['usable'], res['picks'], args.selected_k)
    k = chosen['k']
    if k not in ks:
        raise SystemExit(f'programmes_selected_k {k} is not one of the k values run: {ks}')
    steps = res['steps'].set_index('k')
    threshold = args.threshold if args.threshold else float(steps.loc[k, 'threshold'])
    method = 'programmes_threshold setting' if args.threshold else steps.loc[k, 'method']
    if chosen['extend']:
        log.warning(f'every step of the grid {ks} added a new reliable GEP: k = {k} (the last usable). Extend the grid '
                    f'(programmes_k, or programmes_k_steps) to let the rule stop')
    log.info(f'k = {k} ({chosen["how"]}); density threshold {threshold} ({method})')
    cnmf.consensus(k, density_threshold=threshold, show_clustering=False, close_clustergram_fig=True, build_ref=False)

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    dt = str(threshold).replace('.', '_')
    for stem, name in (('usages', f'{NAME}.usages.k_{k}.dt_{dt}.consensus.txt'),
                       ('scores', f'{NAME}.gene_spectra_score.k_{k}.dt_{dt}.txt'),
                       ('tpm', f'{NAME}.gene_spectra_tpm.k_{k}.dt_{dt}.txt')):
        shutil.copy(run_dir / name, out / f'{stem}.txt')
    shutil.copy(run_dir / f'{NAME}.overdispersed_genes.txt', out / 'genes.txt')
    rel = k_rule.reliability(run_dir, NAME, k, threshold, run_dir / f'{NAME}.spectra.k_{k}.dt_{dt}.consensus.txt', ks,
                             args.rule_threshold, args.cosine, args.n_init)
    rel.round(4).to_csv(out / 'reliability.csv', index=False)
    res['steps'].round(4).to_csv(out / 'k_rule_steps.csv', index=False)
    res['per_gep'].round(4).to_csv(out / 'k_rule_geps.csv.gz', index=False)
    steps_list = sorted({b - a for a, b in zip(ks[:-1], ks[1:], strict=True)})
    (out / 'consensus.json').write_text(json.dumps({
        **grid, 'grid steps': steps_list, 'chosen': chosen, 'threshold': threshold, 'threshold method': method,
        'picks': {str(r): p for r, p in res['picks'].items()},
        'skipped': {str(a): b for a, b in res['skipped'].items()},
        'histograms': {str(a): b for a, b in res['histograms'].items()},
        'rule': {'reproducibility': args.r, 'rule threshold': args.rule_threshold, 'cosine': args.cosine,
                 'n_init': args.n_init},
        'versions': {'cnmf': version('cnmf'), 'scikit-learn': version('scikit-learn')}}, indent=1) + '\n')


# ---- finish ----------------------------------------------------------------------------------------------------
def read_spectra(path: Path) -> pd.DataFrame:
    """A cNMF spectra file (GEPs x genes) as genes x GEPs, columns 'GEP_1'...."""
    t = pd.read_csv(path, sep='\t', index_col=0).T
    t.columns = [f'GEP_{int(c)}' for c in t.columns]
    return t


def drop_old(adata: ad.AnnData, scope: str):
    """A re-run of the stage drops this scope's earlier results first, so no stale column is left."""
    gep = re.compile(rf'^{re.escape(key("GEP", scope))}_\d+$')
    adata.obs = adata.obs[[c for c in adata.obs.columns if not gep.match(c)]]
    gep, cnmf = key('GEP', scope), key('cnmf', scope)
    for store, names in ((adata.obsm, [f'{gep}_{x}' for x in ('usage', 'marker_score', 'programme_score')]),
                         (adata.varm, [f'{cnmf}_{x}' for x in ('scores', 'tpm')])):
        for name in names:            # exact names: another scope's results (e.g. GEP_<subset>_usage) stay
            store.pop(name, None)
    adata.var = adata.var.drop(columns=[c for c in (key('cnmf', scope) + '_used',) if c in adata.var])
    adata.uns.pop(key('programmes', scope), None)


def nets(args) -> dict:
    """The gene-set databases that are present: {name: decoupler net}."""
    from gep_lib.enrich import load_collectri, load_gobp, load_progeny
    out = {}
    for name, path, load in (('progeny', args.progeny, load_progeny), ('gobp', args.gmt, load_gobp),
                             ('collectri', args.collectri, load_collectri)):
        if path:
            out[name] = load(path)
        else:
            log.warning(f'no {name} resource: no {name} enrichment')
    return out


ENRICH_COLUMNS = ['gep', 'cluster', 'database', 'geneset', 'score', 'pval', 'padj', 'significant']


def score_enrichment(scores: pd.DataFrame, databases: dict, pval: float) -> pd.DataFrame:
    """ULM on the cNMF gene scores of every GEP, per database."""
    from gep_lib.enrich import run_ulm
    rows = []
    for db, net in databases.items():
        try:
            rows.append(run_ulm(scores, net, pval).assign(database=db))
        except ValueError as e:               # no gene set with enough genes among the scored genes
            log.warning(f'enrichment by score, {db}: {e}')
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=[c for c in ENRICH_COLUMNS
                                                                                 if c != 'cluster'])


def within_enrichment(ranking: dict, databases: dict, pval: float) -> pd.DataFrame:
    """ULM on the within-cluster rho of every detected gene, per GEP x using cluster and database."""
    from gep_lib.enrich import ulm
    rows = []
    for c in sorted({c for _, c in ranking}):
        cases = {f'{g}|{cl}': s for (g, cl), s in ranking.items() if cl == c}
        mat = pd.DataFrame(cases).T.dropna(axis=1)
        for db, net in databases.items():
            try:
                t = ulm(mat, net, pval)
            except ValueError as e:           # e.g. no gene set with enough genes in this cluster
                log.warning(f'within-cluster enrichment, cluster {c}, {db}: {e}')
                continue
            t[['gep', 'cluster']] = t['case'].str.split('|', n=1, expand=True)
            rows.append(t.drop(columns='case').assign(database=db))
    if not rows:
        return pd.DataFrame(columns=ENRICH_COLUMNS)
    out = pd.concat(rows, ignore_index=True)
    out['gep'] = out['gep'].map(lambda g: int(g.split('_')[-1]))
    return out


def cmd_finish(args):
    from gep_lib import gep_checks as gc
    from gep_lib.excel import write_sheets
    from gep_lib.membership import gep_membership, membership_groups
    scope = args.scope
    k_ = lambda thing: key(thing, scope)          # noqa: E731
    cons = Path(args.consensus)
    meta = json.loads((cons / 'consensus.json').read_text())
    adata = scope_nuclei(args.adata, scope)
    drop_old(adata, scope)
    clusters = k_('cluster')
    labels = adata.obs[clusters].astype(str)
    replicate = args.replicate if args.replicate in adata.obs else ''
    if args.replicate and not replicate:       # the contract lists it as optional and only warns
        log.warning(f'no obs column {args.replicate!r} (replicate): usage summaries without replicates')
    clash = [c for c in labels.unique() if [safe(x) for x in labels.unique()].count(safe(c)) > 1]
    if clash:                                  # they would share a programme score column
        raise SystemExit(f'cluster labels {sorted(clash)} give the same column name: rename them')

    # barcodes as text: numeric barcodes and ones such as 'NA' stay as written, so they match obs names
    first = pd.read_csv(cons / 'usages.txt', sep='\t', nrows=0).columns[0]
    usage = pd.read_csv(cons / 'usages.txt', sep='\t', index_col=0, dtype={first: str}, keep_default_na=False)
    usage = usage.div(usage.sum(axis=1), axis=0)
    usage.columns = [f'GEP_{int(c)}' for c in usage.columns]
    usage = usage.reindex(adata.obs_names)
    geps = list(usage.columns)
    k = len(geps)
    scores, tpm = read_spectra(cons / 'scores.txt'), read_spectra(cons / 'tpm.txt')
    has = usage.notna().all(axis=1).to_numpy()
    sub = adata[has]
    u, lab = usage[has], labels[has]

    # identity and state (gep_lib.gep_checks)
    eta = gc.eta2(u, lab)
    means = gc.cluster_means(u, lab, args.min_cells)
    using = gc.using_clusters(means)
    groups = membership_groups(sub.obs, [clusters] + ([args.order] if args.order else []), args.min_cells)
    member = gep_membership(sub, u, scores, groups, args.membership_genes, args.membership_r2, args.membership_rho,
                            min_cells=args.min_cells)
    top = {f'GEP_{g}': list(d.sort_values('rank')['gene']) for g, d in member.groupby('gep')}
    within, ranking = gc.within_rho(sub.X, sub.var_names, u, lab, using, top)
    within['programme'] = within['rho'] > args.programme_rho
    within['against'] = within['rho'] < -args.programme_rho
    within = within.merge(member[['gep', 'gene', 'rank']].assign(gep=lambda d: 'GEP_' + d['gep'].astype(str)),
                          on=['gep', 'gene'], how='left')

    databases = nets(args)
    score_based = score_enrichment(scores, databases, args.pval)
    inside = within_enrichment(ranking, databases, args.pval)

    # per-nucleus scores: markers on every nucleus; programme genes on their cluster's nuclei only
    marker_genes = {g: list(d.loc[d['kept']].sort_values('rank')['gene']) for g, d in member.groupby('gep')}
    marker = np.column_stack([gc.score(adata, marker_genes.get(int(g.split('_')[1]), []), seed=args.seed)
                              for g in geps])
    prog_genes, prog_cols, prog = {}, [], []
    for (g, c), d in within[within['programme']].groupby(['gep', 'cluster'], sort=False):
        name = f'{k_("GEP")}_{g.split("_")[1]}_cluster_{safe(c)}_programme'
        genes = list(d.sort_values('rank')['gene'])
        prog_genes.setdefault(g, {})[safe(c)] = genes     # h5 keys: a '/' in a label would nest
        prog_cols.append(name)
        prog.append(gc.score(adata, genes, (labels == c).to_numpy(), seed=args.seed))

    # the AnnData: usage in obs (for maps) and obsm; scores in obsm; gene scores in varm
    names = [f'{k_("GEP")}_{g.split("_")[1]}' for g in geps]
    for g, n in zip(geps, names, strict=True):
        adata.obs[n] = usage[g].to_numpy()
    adata.obsm[k_('GEP') + '_usage'] = usage.to_numpy()
    adata.obsm[k_('GEP') + '_marker_score'] = marker
    adata.obsm[k_('GEP') + '_programme_score'] = (np.column_stack(prog) if prog else np.zeros((adata.n_obs, 0)))
    adata.varm[k_('cnmf') + '_scores'] = scores.reindex(adata.var_names).fillna(0).to_numpy()
    adata.varm[k_('cnmf') + '_tpm'] = tpm.reindex(adata.var_names).fillna(0).to_numpy()
    adata.var[k_('cnmf') + '_used'] = adata.var_names.isin(
        (cons / 'genes.txt').read_text().split())

    # long tables, each with a subset column
    rel = pd.read_csv(cons / 'reliability.csv')
    summary = pd.DataFrame({'gep': range(1, k + 1), 'eta2': eta.to_numpy().round(4),
                            'using clusters': [';'.join(using[g]) for g in geps],
                            'marker genes': [len(marker_genes.get(i, [])) for i in range(1, k + 1)],
                            'programme genes': [sum(len(v) for v in prog_genes.get(g, {}).values()) for g in geps],
                            'top genes': [', '.join(top[g][:5]) for g in geps]}).merge(rel, on='gep', how='left')
    gene_scores = member.drop(columns='n_groups').rename(columns={'kept': 'marker'}).merge(
        tpm.stack().rename('tpm').rename_axis(['gene', 'g']).reset_index().assign(
            gep=lambda d: d['g'].str.split('_').str[1].astype(int)).drop(columns='g'), on=['gep', 'gene'], how='left')
    programme = within.assign(gep=within['gep'].str.split('_').str[1].astype(int))
    order_col = args.order if args.order else None
    # mean usage per GEP and group (cluster x order x replicate, whichever are given)
    keys = list(dict.fromkeys([clusters] + [c for c in (order_col, replicate) if c]))
    long = u.set_axis(range(1, k + 1), axis=1).assign(**{c: sub.obs[c].astype(str).to_numpy() for c in keys}).melt(
        id_vars=keys, var_name='gep', value_name='usage')
    usage_summary = (long.groupby(['gep', *keys], observed=True)['usage'].agg(mean_usage='mean', n_nuclei='size')
                     .reset_index().rename(columns={clusters: 'cluster'}))
    enrichment = pd.concat([score_based.assign(method='score', cluster=''), inside.assign(method='within cluster')],
                           ignore_index=True)
    tables = {'geps': summary, 'gene_scores': gene_scores, 'programme_genes': programme,
              'usage_summary': usage_summary, 'enrichment': enrichment,
              'k_rule_steps': pd.read_csv(cons / 'k_rule_steps.csv'),
              'k_rule_geps': pd.read_csv(cons / 'k_rule_geps.csv.gz')}
    for name, df in tables.items():
        df = df.copy()
        df.insert(0, 'subset', args.subset_name)
        df.to_csv(f'{name}.csv.gz', index=False)

    # one Excel tab per GEP: its genes (marker rule), the programme genes per using cluster, the top gene sets
    sheets = {}
    for i in range(1, len(geps) + 1):
        e = enrichment[(enrichment['gep'] == i) & enrichment['significant']]
        sheets[f'GEP {i}'] = [
            gene_scores[gene_scores['gep'] == i].drop(columns='gep'),
            programme[programme['gep'] == i].drop(columns=['gep', 'nuclei']).sort_values(['cluster', 'rank']),
            e.loc[e['score'].abs().sort_values(ascending=False).index].drop(columns=['gep']).head(200)]
    info = {'subset': args.subset_name, 'nuclei': adata.n_obs, 'k': k, 'how k was chosen': meta['chosen']['how'],
            'density threshold': f"{meta['threshold']} ({meta['threshold method']})",
            'marker genes': f'top {args.membership_genes} genes by cNMF score; group means follow usage across '
                            f'{clusters}{" x " + order_col if order_col else ""} groups: R² > {args.membership_r2}, '
                            f'Spearman > {args.membership_rho}',
            'programme genes': f'the same genes; within-cluster Spearman rho with usage > {args.programme_rho}, in '
                               'each using cluster (knee of the cluster mean usages)',
            'enrichment': 'decoupler ULM; score = on the cNMF gene scores; within cluster = on the within-cluster rho '
                          f'of every gene detected in >= {gc.MIN_DETECTED:.0%} of the cluster; significant: '
                          f'BH-adjusted p < {args.pval}', **json.loads(args.settings)}
    write_sheets(f'{k_("programmes")}.xlsx', sheets, info)

    adata.uns[k_('programmes')] = {
        'scope': scope or 'whole data', 'k': k, 'chosen': meta['chosen'], 'threshold': meta['threshold'],
        'threshold_method': meta['threshold method'],
        'grid': {kk: meta[kk] for kk in ('k', 'grid', 'k_step', 'clusters', 'grid steps')},
        'picks': meta['picks'], 'k_rule': {'rule': meta['rule'], 'histograms': meta['histograms']},
        'genes': {'cnmf genes': meta['genes'], 'from': meta['genes_from']},
        'nuclei': {'scope': adata.n_obs, 'with usage': int(has.sum())},
        'gep_names': names, 'programme_score_names': prog_cols,
        'gene_lists': {n: {'top': top[g][:args.membership_genes], 'marker': marker_genes.get(int(g.split('_')[1]), []),
                           'programme': prog_genes.get(g, {})} for g, n in zip(geps, names, strict=True)},
        'columns': {'clusters': clusters, 'usage': names, 'usage_obsm': k_('GEP') + '_usage',
                    'marker_obsm': k_('GEP') + '_marker_score', 'programme_obsm': k_('GEP') + '_programme_score',
                    'scores_varm': k_('cnmf') + '_scores', 'tpm_varm': k_('cnmf') + '_tpm',
                    'used_var': k_('cnmf') + '_used', 'order': order_col or ''},
        'rule': {'min_cells': args.min_cells, 'genes': args.membership_genes, 'r2': args.membership_r2,
                 'rho': args.membership_rho, 'programme_rho': args.programme_rho, 'pval': args.pval,
                 'min_detected': gc.MIN_DETECTED, 'databases': sorted(databases),
                 'groups': int(member['n_groups'].max()) if len(member) else 0},
        'settings': json.loads(args.settings),
        'versions': {**meta['versions'], 'scanpy': version('scanpy'), 'anndata': version('anndata'),
                     'decoupler': version('decoupler')}}
    write_plain(adata, args.out)
    log.info(f'{adata.n_obs:,} nuclei, k = {k}; marker genes per GEP median '
             f'{int(np.median(summary["marker genes"]))}; {len(prog_cols)} programme scores -> {args.out}')


# ---- command line ----------------------------------------------------------------------------------------------
def build_parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest='command', required=True)
    pr = sub.add_parser('prepare', help='counts, cNMF genes and the k grid; cnmf prepare')
    pr.add_argument('--adata', required=True, help='the scope\'s AnnData from the clusters stage')
    pr.add_argument('--scope', default='', help='subset name; empty for the whole data')
    pr.add_argument('--k', type=int, nargs='*', default=[], help='k values; default: the grid')
    pr.add_argument('--k-step', type=int, default=10)
    pr.add_argument('--k-steps', type=int, default=6)
    pr.add_argument('--hvgs', default='', help='file with one gene per line; default: the clusters stage\'s HVGs')
    pr.add_argument('--n-iters', type=int, default=100)
    pr.add_argument('--seed', type=int, default=444)
    pr.add_argument('--selected-k', type=int, default=0, help='checked against the grid; 0 = the k rule')
    c = sub.add_parser('consensus', help='cnmf combine, the k rule, cnmf consensus at the chosen k')
    c.add_argument('--run', required=True, help='folder holding cnmf/ (prepare plus every factorize result)')
    c.add_argument('--r', type=float, nargs='+', default=[0.8, 0.9], help='reproducibility cut-offs')
    c.add_argument('--rule-threshold', type=float, default=0.1)
    c.add_argument('--cosine', type=float, default=0.9)
    c.add_argument('--n-init', type=int, default=10)
    c.add_argument('--selected-k', type=int, default=0, help='0 = the k rule')
    c.add_argument('--threshold', type=float, default=0, help='0 = per k (Otsu)')
    c.add_argument('--out', required=True)
    f = sub.add_parser('finish', help='the AnnData, tables and Excel')
    f.add_argument('--adata', required=True)
    f.add_argument('--consensus', required=True, help='the consensus folder')
    f.add_argument('--scope', default='')
    f.add_argument('--subset-name', default='all')
    f.add_argument('--order', default='', help='obs column with an ordered condition (e.g. age)')
    f.add_argument('--replicate', default='')
    for name in ('gmt', 'collectri', 'progeny'):
        f.add_argument(f'--{name}', default='', help='gene-set resource; empty = left out')
    f.add_argument('--min-cells', type=int, default=20)
    f.add_argument('--membership-genes', type=int, default=200)
    f.add_argument('--membership-r2', type=float, default=0.5)
    f.add_argument('--membership-rho', type=float, default=0.5)
    f.add_argument('--programme-rho', type=float, default=0.2)
    f.add_argument('--pval', type=float, default=0.05)
    f.add_argument('--seed', type=int, default=444)
    f.add_argument('--settings', default='{}', help='JSON: the stage settings, for the record')
    f.add_argument('--out', required=True)
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    {'prepare': cmd_prepare, 'consensus': cmd_consensus, 'finish': cmd_finish}[args.command](args)


if __name__ == '__main__':
    handler = logging.StreamHandler()
    handler.setFormatter(logging.Formatter('{asctime} {levelname} {message}', style='{'))
    logging.basicConfig(level=logging.INFO, handlers=[handler])
    main()
